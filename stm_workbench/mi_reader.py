"""PicoView/Molecular Imaging image files with bounded 16/32-bit decoding.

Format conventions were checked against Gwyddion's official mifile.c:
https://svn.code.sf.net/p/gwyddion/code/trunk/gwyddion/modules/file/mifile.c
Binary image samples are signed little-endian, divided by 2**(bits-1),
then multiplied by bufferRange in bufferUnit. File rows run bottom to top;
Trace/Retrace and scanUp do not require an additional X/Y inversion.
ASCII and spectroscopy are deliberately rejected, not guessed.

Some PicoView images append three uint8 thumbnail colour planes. The header's
thumbnail WxH declares exactly W*H*3 additional bytes after all image buffers.
Layout reference (format specification, independent implementation below):
https://github.com/SIP-AAU/Magni/blob/6328dc98a273506f433af52e6bd394754a844550/magni/afm/io/_data_attachment.py#L131
"""
from __future__ import annotations

import re

import numpy as np


MI_MAGIC = b"fileType      Image"
_PREFIXES = {"p": 1e-12, "n": 1e-9, "u": 1e-6, "µ": 1e-6,
             "μ": 1e-6, "m": 1e-3, "c": 1e-2, "k": 1e3, "M": 1e6}


def _unit_scale(unit):
    """Convert common SPM units to SI; preserve other explicitly named units."""
    if unit in {"Å", "angstrom"}:
        return 1e-10, "m"
    if len(unit) >= 2 and unit[0] in _PREFIXES and unit[1:] in {"m", "A", "V", "N", "Hz"}:
        return _PREFIXES[unit[0]], unit[1:]
    return 1., unit


def _positive_number(value, field):
    try:
        number = float(value)
    except (ValueError, TypeError) as exc:
        raise ValueError("MI has missing or invalid " + field) from exc
    if not np.isfinite(number) or number <= 0:
        raise ValueError("MI " + field + " must be finite and positive")
    return number


def read_mi(content, filename):
    from .data_io import MAX_FILE_BYTES, MAX_HEADER_BYTES, MAX_PIXELS, _channel, _shape

    if len(content) > MAX_FILE_BYTES:
        raise ValueError("MI file exceeds the 128 MiB limit")
    if not content.startswith(MI_MAGIC):
        raise ValueError("Only MI Image files are supported; MI spectroscopy is not a 2-D image")
    header = content[:MAX_HEADER_BYTES]
    marker = re.search(rb"(?m)^data          ([^\r\n]*)\r?\n", header)
    if marker is None:
        raise ValueError("MI data header terminator is missing or header is too large")
    encoding = marker.group(1).strip().decode("ascii") or "BINARY"
    if encoding not in {"BINARY", "BINARY_32"}:
        raise ValueError("Unsupported MI encoding " + encoding + "; use BINARY/BINARY_32 MI or export GSF from Gwyddion")
    offset = marker.end()
    # Legacy instrument comments may contain local non-UTF-8 bytes. Keys are
    # ASCII; latin-1 fallback preserves each byte without affecting numbers.
    try:
        header_text = content[:marker.start()].decode("utf-8")
        header_encoding = "utf-8"
    except UnicodeDecodeError:
        header_text = content[:marker.start()].decode("latin-1")
        header_encoding = "latin-1"
    global_fields, buffers = {}, []
    fields = global_fields
    for line in header_text.splitlines():
        if not line.strip() or line.startswith(" "):
            continue
        if len(line) < 14:
            raise ValueError("Invalid MI fixed-width header line")
        key, value = line[:14].strip(), line[14:].strip()
        if key == "bufferLabel":
            fields = {}
            buffers.append(fields)
        if key in fields:
            raise ValueError("Duplicate MI header field: " + key)
        fields[key] = value
    if global_fields.get("fileType") != "Image":
        raise ValueError("MI fileType must be Image")
    try:
        nx, ny = _shape(int(global_fields["xPixels"]), int(global_fields["yPixels"]))
    except KeyError as exc:
        raise ValueError("MI image is missing pixel dimensions") from exc
    if not buffers or len(buffers) > 64 or nx * ny * len(buffers) > MAX_PIXELS:
        raise ValueError("MI requires 1-64 channels and at most 16M total samples")
    dtype = np.dtype("<i2" if encoding == "BINARY" else "<i4")
    count = nx * ny
    image_end = offset + count * len(buffers) * dtype.itemsize
    thumbnail = None
    if "thumbnail" in global_fields:
        dimensions = re.fullmatch(r"([0-9]+)x([0-9]+)", global_fields["thumbnail"])
        if dimensions is None:
            raise ValueError("MI 缩略图尺寸无效，应为宽x高。")
        width, height = map(int, dimensions.groups())
        if width < 1 or height < 1 or width * height > MAX_PIXELS:
            raise ValueError("MI 缩略图尺寸超出允许范围。")
        thumbnail = {"width": width, "height": height, "bytes": width * height * 3,
                     "layout": "uint8_RGB_planes_after_image_buffers", "used_for_analysis": False}
    expected_size = image_end + (thumbnail["bytes"] if thumbnail else 0)
    if len(content) < image_end:
        raise ValueError(f"MI 图像数据不完整：{nx}×{ny}，{len(buffers)} 个通道，{encoding}；"
                         f"缺少 {image_end - len(content):,} 字节。请检查文件是否完整保存。")
    if image_end <= len(content) < expected_size:
        raise ValueError(f"MI 图像后的缩略图数据不完整：缺少 {expected_size - len(content):,} 字节。")
    if len(content) != expected_size:
        raise ValueError(f"MI 文件有无法识别的尾部数据：多出 {len(content) - expected_size:,} 字节；"
                         "已核对图像通道及声明的缩略图尺寸。")
    dx = (_positive_number(global_fields["xLength"], "xLength") * 1e9 / nx
          if "xLength" in global_fields else None)
    dy = (_positive_number(global_fields["yLength"], "yLength") * 1e9 / ny
          if "yLength" in global_fields else None)
    channels = []
    denominator = float(2 ** (8 * dtype.itemsize - 1))
    for index, fields in enumerate(buffers):
        buffer_range = _positive_number(fields.get("bufferRange"), "bufferRange")
        unit = fields.get("bufferUnit", "")
        factor, z_unit = _unit_scale(unit)
        data = np.frombuffer(content, dtype=dtype, count=count,
                             offset=offset + index * count * dtype.itemsize)
        data = data.reshape(ny, nx)[::-1].astype(np.float64)
        data *= buffer_range * factor / denominator
        title = fields.get("bufferLabel") or f"Channel {index}"
        direction = fields.get("direction") or fields.get("trace")
        if direction:
            title += " (" + direction + ")"
        metadata = {
            "source_format": "MI", "source_file": filename,
            "source_channel": index, "source_encoding": encoding,
            "source_header_encoding": header_encoding,
            "source_fields": dict(global_fields), "source_channel_fields": dict(fields),
            "source_xy_unit": "m", "source_z_unit": unit,
            "scale_source": "file" if dx is not None and dy is not None else "unknown",
            "z_scale_known": bool(unit), "signal_kind": "instrument_channel",
            "data_kind": "height" if fields.get("bufferLabel", "").lower() in {"topography", "height"} else "scalar",
            "import_transform": "flip_rows_bottom_to_top; no column flip",
            "scan_direction": {"FALSE": "top_to_bottom", "TRUE": "bottom_to_top"}.get(global_fields.get("scanUp")),
        }
        if thumbnail:
            metadata["source_thumbnail"] = thumbnail.copy()
        channels.append(_channel(data, dx, dy, z_unit, title, metadata, index))
    return channels
