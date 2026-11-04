"""Bounded numerical STM exchange: Gwyddion GWYP/GSF and NumPy files.

Data remain in file row order (top down); XY pixel spacing is positive nm.
Unknown scale is None, never an invented 1 nm. GWY support covers 2-D
GwyDataField channels in GWYP files, not arbitrary Gwyddion object types.
"""
from __future__ import annotations

import io
import json
from pathlib import Path
import re
import struct
import zipfile

import numpy as np

MAX_FILE_BYTES = 128 * 1024 * 1024
MAX_PIXELS = 16_777_216
MAX_HEADER_BYTES = 1024 * 1024
GSF_MAGIC = b"Gwyddion Simple Field 1.0\n"
LENGTH_TO_NM = {"m": 1e9, "cm": 1e7, "mm": 1e6, "um": 1e3,
                "µm": 1e3, "μm": 1e3, "nm": 1., "pm": .001,
                "Å": .1, "angstrom": .1}


def _shape(nx, ny):
    if isinstance(nx, bool) or isinstance(ny, bool):
        raise ValueError("Invalid image dimensions")
    nx, ny = int(nx), int(ny)
    if nx <= 0 or ny <= 0 or nx * ny > MAX_PIXELS:
        raise ValueError("Image dimensions must be positive and at most 16M pixels")
    return nx, ny


def _spacing(value, name):
    if value is None:
        return None
    value = float(value)
    if not np.isfinite(value) or value <= 0:
        raise ValueError(name + " must be finite and positive")
    return value


def _channel(data, dx_nm, dy_nm, z_unit, title, metadata, channel_id=0):
    array = np.asarray(data)
    if array.ndim != 2 or array.dtype.kind not in "biuf":
        raise ValueError("STM channel must be a real numeric 2-D array")
    _shape(array.shape[1], array.shape[0])
    array = array.astype(np.float64, copy=True)
    array[~np.isfinite(array)] = np.nan
    if not np.any(np.isfinite(array)):
        raise ValueError("STM channel has no valid data")
    dx_nm, dy_nm = _spacing(dx_nm, "dx_nm"), _spacing(dy_nm, "dy_nm")
    info = dict(metadata or {})
    info.update(physical_scale_known=dx_nm is not None and dy_nm is not None,
                row_order="top_to_bottom", column_order="left_to_right",
                invalid_pixels=int(np.count_nonzero(~np.isfinite(array))))
    return {"data": array, "dx_nm": dx_nm, "dy_nm": dy_nm,
            "z_unit": str(z_unit or ""), "title": str(title),
            "metadata": info, "channel_id": channel_id}


def _physical_scale(xreal, yreal, unit, nx, ny):
    factor = LENGTH_TO_NM.get(unit)
    if factor is None or xreal is None or yreal is None:
        return None, None
    return (_spacing(float(xreal) * factor / nx, "dx_nm"),
            _spacing(float(yreal) * factor / ny, "dy_nm"))


def _read_gsf(content, filename):
    end = content.find(b"\0", 0, MAX_HEADER_BYTES)
    if end < 0:
        raise ValueError("GSF header terminator missing or header too large")
    fields = {}
    for line in content[len(GSF_MAGIC):end].decode("utf-8").splitlines():
        if not line.strip():
            continue
        key, sep, value = line.partition("=")
        key = key.strip()
        if not sep or not re.fullmatch(r"[A-Za-z_][A-Za-z_0-9]*", key):
            raise ValueError("Invalid GSF header line")
        if key in fields:
            raise ValueError("Duplicate GSF field: " + key)
        fields[key] = value.strip()
    try:
        nx, ny = _shape(int(fields["XRes"]), int(fields["YRes"]))
    except KeyError as exc:
        raise ValueError("GSF is missing pixel dimensions") from exc
    offset = (end // 4 + 1) * 4
    if any(content[end:offset]) or len(content) != offset + 4 * nx * ny:
        raise ValueError("Truncated GSF, invalid padding, or trailing bytes")
    data = np.frombuffer(content, dtype="<f4", count=nx * ny, offset=offset).reshape(ny, nx)
    dx, dy = _physical_scale(fields.get("XReal"), fields.get("YReal"),
                             fields.get("XYUnits", ""), nx, ny)
    metadata = {"source_format": "GSF", "source_file": filename,
                "source_fields": fields, "scale_source": "file" if dx is not None else "unknown"}
    return [_channel(data, dx, dy, fields.get("ZUnits", ""),
                     fields.get("Title", Path(filename).stem), metadata)]


class _GwyReader:
    """Decode the documented GWYP serialization with byte/depth/item limits."""

    def __init__(self, data):
        self.data, self.pos, self.items = data, 4, 0

    def take(self, count, limit):
        if count < 0 or self.pos + count > limit:
            raise ValueError("Truncated Gwyddion object")
        start = self.pos
        self.pos += count
        return self.data[start:self.pos]

    def string(self, limit):
        end = self.data.find(b"\0", self.pos, min(limit, self.pos + MAX_HEADER_BYTES))
        if end < 0:
            raise ValueError("Unterminated Gwyddion string")
        value = self.data[self.pos:end].decode("utf-8")
        self.pos = end + 1
        return value

    def number(self, code, limit):
        fmt = {"b": "B", "c": "B", "i": "i", "q": "q", "d": "d", "u": "I"}[code]
        return struct.unpack("<" + fmt, self.take(struct.calcsize(fmt), limit))[0]

    def object(self, limit, depth=0):
        if depth > 32:
            raise ValueError("Gwyddion object nesting exceeds 32")
        name = self.string(limit)
        size = self.number("u", limit)
        end = self.pos + size
        if end > limit:
            raise ValueError("Truncated Gwyddion object payload")
        fields = {}
        while self.pos < end:
            key = self.string(end)
            if key in fields:
                raise ValueError("Duplicate Gwyddion object component")
            kind = self.take(1, end).decode("ascii")
            fields[key] = self.value(kind, end, depth)
            self.items += 1
            if self.items > 100_000:
                raise ValueError("Too many Gwyddion components")
        return {"__type__": name, "fields": fields}

    def value(self, kind, limit, depth):
        if kind in "bciqd":
            return self.number(kind, limit)
        if kind == "s":
            return self.string(limit)
        if kind == "o":
            return self.object(limit, depth + 1)
        if kind in "CIQDSO":
            count = self.number("u", limit)
            if not 0 < count <= MAX_PIXELS:
                raise ValueError("Invalid Gwyddion array length")
            if kind in "CIQD":
                dtype = np.dtype({"C": "u1", "I": "<i4", "Q": "<i8", "D": "<f8"}[kind])
                return np.frombuffer(self.take(count * dtype.itemsize, limit), dtype=dtype)
            if count > 100_000:
                raise ValueError("Too many Gwyddion string/object array items")
            return [self.value(kind.lower(), limit, depth) for _ in range(count)]
        raise ValueError("Unsupported Gwyddion component type: " + kind)


def _gwy_fields(obj, expected):
    if not isinstance(obj, dict) or obj.get("__type__") != expected:
        raise ValueError("Expected Gwyddion object " + expected)
    return obj["fields"]


def _gwy_unit(obj):
    unit = "" if obj is None else _gwy_fields(obj, "GwySIUnit").get("unitstr", "")
    # GWYP's GwySIUnit deliberately ignores prefixes; values are already base SI.
    if unit in LENGTH_TO_NM:
        return "m"
    if unit in {"nA", "pA", "uA", "µA", "mA", "mV", "uV", "µV"}:
        return unit[-1]
    return unit


def _read_gwy(content, filename):
    reader = _GwyReader(content)
    root = _gwy_fields(reader.object(len(content)), "GwyContainer")
    if reader.pos != len(content):
        raise ValueError("Trailing bytes after Gwyddion root container")
    keys = sorted((k for k in root if re.fullmatch(r"/\d+/data", k)),
                  key=lambda k: int(k.split("/")[1]))
    channels = []
    for key in keys:
        fields = _gwy_fields(root[key], "GwyDataField")
        try:
            nx, ny = _shape(fields["xres"], fields["yres"])
            data = np.asarray(fields["data"], dtype=float)
        except KeyError as exc:
            raise ValueError("Gwyddion data field is missing required component") from exc
        if data.size != nx * ny:
            raise ValueError("Gwyddion data length does not match image dimensions")
        data = data.reshape(ny, nx).copy()
        channel_id = int(key.split("/")[1])
        mask_obj = root.get(f"/{channel_id}/mask")
        if mask_obj is not None:
            mask_fields = _gwy_fields(mask_obj, "GwyDataField")
            mask = np.asarray(mask_fields.get("data", []))
            if (mask_fields.get("xres"), mask_fields.get("yres")) != (nx, ny) or mask.size != data.size:
                raise ValueError("Gwyddion mask dimensions do not match channel")
            data[mask.reshape(ny, nx) != 0] = np.nan
        xyunit = _gwy_unit(fields.get("si_unit_xy"))
        # GwySIUnit serializes base units; supported file units are interpreted explicitly.
        dx, dy = _physical_scale(fields.get("xreal"), fields.get("yreal"), xyunit, nx, ny)
        meta_obj = root.get(f"/{channel_id}/meta")
        metadata = {"source_format": "GWYP", "source_file": filename,
                    "source_channel": channel_id, "source_xy_unit": xyunit,
                    "source_xreal": fields.get("xreal"), "source_yreal": fields.get("yreal"),
                    "source_xoff": fields.get("xoff", 0.), "source_yoff": fields.get("yoff", 0.),
                    "scale_source": "file" if dx is not None else "unknown",
                    "source_metadata": _gwy_fields(meta_obj, "GwyContainer") if meta_obj else {}}
        channels.append(_channel(data, dx, dy, _gwy_unit(fields.get("si_unit_z")),
                                 root.get(key + "/title", f"Channel {channel_id}"), metadata, channel_id))
    if not channels:
        raise ValueError("This GWY file contains no 2-D GwyDataField image channels")
    return channels


def _safe_npy(content):
    stream = io.BytesIO(content)
    version = np.lib.format.read_magic(stream)
    if version == (1, 0):
        shape, fortran, dtype = np.lib.format.read_array_header_1_0(stream)
    elif version == (2, 0):
        shape, fortran, dtype = np.lib.format.read_array_header_2_0(stream)
    else:
        raise ValueError("Only NPY format versions 1 and 2 are supported")
    if dtype.hasobject or dtype.kind not in "biufUS" or len(shape) > 2:
        raise ValueError("NPY must contain real numerical data or plain scalar metadata; no objects")
    count = 1
    for size in shape:
        count *= size
    if count <= 0 or count > MAX_PIXELS or count * dtype.itemsize > MAX_FILE_BYTES:
        raise ValueError("NPY array exceeds the supported size")
    if len(content) - stream.tell() != count * dtype.itemsize:
        raise ValueError("NPY data length does not match its declared shape")
    return np.frombuffer(content, dtype=dtype, count=count, offset=stream.tell()).reshape(shape, order="F" if fortran else "C")


def _read_numpy(content, filename):
    if filename.lower().endswith(".npy"):
        array = _safe_npy(content)
        return [_channel(array, None, None, "", Path(filename).stem,
                         {"source_format": "NPY", "source_file": filename, "scale_source": "unknown"})]
    with zipfile.ZipFile(io.BytesIO(content)) as archive:
        entries = archive.infolist()
        if len(entries) > 256 or sum(x.file_size for x in entries) > MAX_FILE_BYTES:
            raise ValueError("NPZ expands beyond the supported size")
        arrays = {}
        for entry in entries:
            if not entry.filename.endswith(".npy") or entry.filename[:-4] in arrays:
                raise ValueError("NPZ has unsupported or duplicate entries")
            arrays[entry.filename[:-4]] = _safe_npy(archive.read(entry))
        def scalar(key, default):
            if key not in arrays:
                return default
            value = arrays[key]
            if value.size != 1:
                raise ValueError("NPZ metadata " + key + " must be scalar")
            return value.item()
        dx, dy = scalar("dx_nm", None), scalar("dy_nm", None)
        z_unit = scalar("z_unit", "")
        metadata = {"source_format": "NPZ", "source_file": filename,
                    "scale_source": "file" if dx is not None and dy is not None else "unknown"}
        if "metadata_json" in arrays:
            extra = json.loads(str(scalar("metadata_json", "{}")))
            if not isinstance(extra, dict):
                raise ValueError("NPZ metadata_json must encode an object")
            metadata["source_metadata"] = extra
        keys = ["data"] if "data" in arrays else [k for k in arrays if k not in
                {"dx_nm", "dy_nm", "z_unit", "metadata_json", "mask", "valid_mask", "title"}]
        result = []
        for key in keys:
            data = arrays[key]
            if data.ndim != 2:
                continue
            data = np.asarray(data, dtype=float).copy()
            if key == "data" and "valid_mask" in arrays:
                mask = arrays["valid_mask"]
                if mask.shape != data.shape:
                    raise ValueError("NPZ valid_mask dimensions do not match data")
                data[~mask.astype(bool)] = np.nan
            result.append(_channel(data, dx, dy, z_unit, scalar("title", key), metadata, key))
        if not result:
            raise ValueError("NPZ contains no supported real 2-D image arrays")
        return result


def load_bytes(filename, content, channel=None, *, dx_nm=None, dy_nm=None, max_dimension=None):
    """Read supported bytes; channel is actual channel_id or an exact unique title.

    Explicit dx_nm/dy_nm are a manual scale override and are recorded as such.
    Without scale metadata, channels are viewable but unsuitable for nm-based FFT.
    Native numerical resolution is retained by default. Explicit max_dimension=512
    enables area downsampling; it preserves scan extent but loses fine detail.
    """
    content = bytes(content)
    if len(content) > MAX_FILE_BYTES:
        raise ValueError("File exceeds the 128 MiB import limit")
    suffix = Path(filename).suffix.lower()
    if content.startswith(GSF_MAGIC):
        channels = _read_gsf(content, filename)
    elif suffix == ".mi" or content.startswith(b"fileType"):
        from .mi_reader import read_mi
        channels = read_mi(content, filename)
    elif content.startswith(b"GWYP"):
        channels = _read_gwy(content, filename)
    elif suffix in (".npy", ".npz"):
        channels = _read_numpy(content, filename)
    elif suffix in (".tif", ".tiff", ".png"):
        from .raster_reader import read_raster
        channels = read_raster(content, filename)
    else:
        raise ValueError("不支持此格式。可直接导入 MI、TIFF、PNG、GWY、GSF、NPY 或 NPZ。")
    if (dx_nm is None) != (dy_nm is None):
        raise ValueError("Manual physical scale requires both dx_nm and dy_nm")
    if dx_nm is not None:
        for item in channels:
            item["dx_nm"], item["dy_nm"] = _spacing(dx_nm, "dx_nm"), _spacing(dy_nm, "dy_nm")
            item["metadata"].update(physical_scale_known=True, scale_source="manual_override")
    if channel is not None:
        matches = [x for x in channels if str(x["channel_id"]) == str(channel)]
        if not matches:
            matches = [x for x in channels if x["title"] == channel]
        if len(matches) != 1:
            raise ValueError("Channel selection must identify exactly one channel")
        channels = matches
    if max_dimension is None:
        return channels
    if max_dimension != 512:
        raise ValueError("Import resolution must be native (None) or 512")
    from .import_resize import resize_channel
    return [resize_channel(item, max_dimension) for item in channels]


def load_file(path, channel=None, *, dx_nm=None, dy_nm=None, max_dimension=None):
    path = Path(path)
    if path.stat().st_size > MAX_FILE_BYTES:
        raise ValueError("File exceeds the 128 MiB import limit")
    return load_bytes(path.name, path.read_bytes(), channel, dx_nm=dx_nm, dy_nm=dy_nm,
                      max_dimension=max_dimension)


def gsf_bytes(data, dx_nm, dy_nm, z_unit="", metadata=None):
    """Encode GSF; NaN invalid regions require Gwyddion >= 2.57 for masked import.

    Z data are converted from common prefixed SI units to base units on export.
    The complete output grid includes invalid boundary pixels; no fake heights.
    """
    item = _channel(data, dx_nm, dy_nm, z_unit, "Corrected STM", {})
    if not item["metadata"]["physical_scale_known"]:
        raise ValueError("GSF export requires known physical XY pixel spacing")
    data = item["data"]
    ny, nx = data.shape
    z_unit = str(z_unit or "")
    z_factor = 1.
    if z_unit in LENGTH_TO_NM:
        z_factor, z_unit = LENGTH_TO_NM[z_unit] * 1e-9, "m"
    elif z_unit in {"nA", "pA", "uA", "µA", "mA", "mV", "uV", "µV"}:
        z_factor = {"n": 1e-9, "p": 1e-12, "u": 1e-6, "µ": 1e-6, "m": 1e-3}[z_unit[0]]
        z_unit = z_unit[-1]
    meta = dict(metadata or {})
    fields = {"XRes": nx, "YRes": ny, "XReal": format(nx * item["dx_nm"] * 1e-9, ".17g"),
              "YReal": format(ny * item["dy_nm"] * 1e-9, ".17g"),
              "XYUnits": "m", "ZUnits": z_unit, "Title": meta.pop("title", "Corrected STM")}
    if item["metadata"]["invalid_pixels"]:
        fields["InvalidData"] = "NaN; import with Gwyddion >= 2.57 to obtain masked invalid pixels"
    for key, value in meta.items():
        if re.fullmatch(r"[A-Za-z_][A-Za-z_0-9]*", str(key)) and key not in fields:
            fields[key] = value if isinstance(value, str) else json.dumps(value, ensure_ascii=False)
    header = GSF_MAGIC + "".join(f"{key} = {str(value).replace(chr(10), ' ').replace(chr(13), ' ').replace(chr(0), '')}\n"
                                   for key, value in fields.items()).encode("utf-8")
    if len(header) > MAX_HEADER_BYTES:
        raise ValueError("GSF metadata is too large")
    scaled = data * z_factor
    if np.any(np.isfinite(scaled) & (np.abs(scaled) > np.finfo(np.float32).max)):
        raise ValueError("Values exceed GSF float32 range")
    return header + b"\0" * (4 - len(header) % 4) + scaled.astype("<f4").tobytes()


def save_gsf(path, data, dx_nm, dy_nm, z_unit="", metadata=None):
    Path(path).write_bytes(gsf_bytes(data, dx_nm, dy_nm, z_unit, metadata))
