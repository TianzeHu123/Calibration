"""Read numerical STM channels for PicoLITH without changing their measurements.

Native parsers are shared with STM Workbench. Raster inputs retain the existing
PicoLITH luminance and single-frame semantics. Display/detection preparation is
explicit and never writes interpolated pixels back into the source channel.
"""
from __future__ import annotations

from pathlib import Path
import re

import numpy as np
from scipy import ndimage as ndi


def is_native_stm_path(path) -> bool:
    path = Path(path)
    with path.open("rb") as stream:
        header = stream.read(32)
    return (path.suffix.lower() in {".mi", ".gwy", ".gsf"}
            or header.startswith((b"fileType", b"GWYP", b"Gwyddion Simple Field 1.0\n")))


def _automatic_channel(channels):
    height = []
    for item in channels:
        metadata = item.get("metadata", {})
        fields = metadata.get("source_channel_fields", {})
        label = " ".join(str(x) for x in (item["title"], fields.get("bufferLabel", ""))).lower()
        is_height = (metadata.get("data_kind") == "height"
                     or re.search(r"\b(height|topography|topographic)\b|高度|形貌", label))
        if not is_height:
            continue
        direction = " ".join(str(x) for x in (label, fields.get("direction", ""), fields.get("trace", ""))).lower()
        reverse = re.search(r"\b(retrace|backward|backwards|reverse)\b|反扫|回扫", direction)
        trace = not reverse and re.search(r"\b(trace|forward|forwards)\b|正扫", direction)
        height.append((not bool(trace), item))
    if height:
        is_other, item = min(height, key=lambda pair: pair[0])
        reason = "自动选择高度/形貌正扫通道" if not is_other else "未找到高度正扫通道，自动选择首个高度/形貌通道"
        return item, reason
    return channels[0], "未识别到高度/形貌通道，使用首个图像通道；请核对通道用途"


def read_stm_source(path, channel="auto") -> dict:
    """Return one native numerical channel, metadata, and all channel descriptors.

    Explicit selection uses the actual channel ID, including nonconsecutive GWY
    IDs. The original array resolution and invalid pixels are retained. Unknown
    physical scale stays None; a raster intensity is not labeled as height.
    """
    path = Path(path)
    native = is_native_stm_path(path)
    if not native and path.suffix.lower() in {".sxm", ".spm", ".nid"}:
        raise ValueError("尚未支持 {} 原始格式；请提供样例以增加读取支持，或先用 Gwyddion 导出 GSF。".format(path.suffix))
    if native or path.suffix.lower() in {".npy", ".npz"}:
        from stm_workbench.data_io import load_file
        channels = load_file(path)
    else:
        from PIL import UnidentifiedImageError
        from stm_calibration import _load_legacy_image
        try:
            data = _load_legacy_image(str(path))
        except UnidentifiedImageError as exc:
            raise ValueError("无法识别此 STM 文件格式。原始图像目前支持 MI、GWY、GSF，普通图片支持 JPG、PNG、TIFF；其他格式请先导出 GSF。") from exc
        fmt = path.suffix.lstrip(".").upper() or "RASTER"
        channels = [{"data": data, "channel_id": 0, "title": path.stem,
                     "dx_nm": None, "dy_nm": None, "z_unit": "",
                     "metadata": {"source_format": fmt, "source_file": path.name,
                                  "physical_scale_known": False, "scale_source": "unknown",
                                  "row_order": "top_to_bottom", "column_order": "left_to_right",
                                  "invalid_pixels": 0, "data_kind": "intensity",
                                  "signal_kind": "raster_intensity"}}]
    if channel is None or str(channel) == "auto":
        selected, reason = _automatic_channel(channels)
        if not native and path.suffix.lower() not in {".npy", ".npz"}:
            reason = "普通图片：按原始灰度或 RGB 亮度读取，不解释为高度数据"
    else:
        matches = [item for item in channels if str(item["channel_id"]) == str(channel)]
        if len(matches) != 1:
            raise ValueError("文件中没有唯一对应的通道 ID：{}".format(channel))
        selected, reason = matches[0], "手动选择通道 ID {}".format(channel)
    data = np.asarray(selected["data"], dtype=np.float64)
    if data.ndim != 2 or min(data.shape) < 2:
        raise ValueError("STM 图像宽高须至少为 2 像素")
    result = dict(selected)
    result["data"] = data
    result["metadata"] = dict(selected["metadata"])
    result["channels"] = [
        {"channel_id": item["channel_id"], "title": item["title"],
         "shape": tuple(item["data"].shape), "dx_nm": item["dx_nm"],
         "dy_nm": item["dy_nm"], "z_unit": item["z_unit"]}
        for item in channels]
    result["selection_reason"] = reason
    result["source_format"] = result["metadata"].get("source_format", path.suffix.lstrip(".").upper())
    result["source_path"] = str(path.resolve())
    result["valid_mask"] = np.isfinite(data)
    return result


def prepare_analysis_image(source: dict) -> tuple[np.ndarray, np.ndarray]:
    """Return finite convolution working data and an explicit observation mask.

    Invalid pixels receive nearest-neighbour values only in this working copy.
    Their mask must accompany detection, which excludes their centroid windows.
    The caller must keep source['data'] for display/provenance, not this copy.
    """
    data = np.asarray(source["data"], dtype=np.float64)
    if data.ndim != 2 or min(data.shape) < 2:
        raise ValueError("STM 图像宽高须至少为 2 像素")
    valid = np.asarray(source.get("valid_mask", np.isfinite(data)), dtype=bool).copy()
    if valid.shape != data.shape:
        raise ValueError("有效像素掩膜尺寸与 STM 图像不一致")
    if np.any(valid & ~np.isfinite(data)):
        raise ValueError("有效像素掩膜包含 NaN 或无穷大测量值")
    if not valid.any():
        raise ValueError("STM 图像没有有效测量像素")
    working = data.copy()
    if not valid.all():
        nearest = ndi.distance_transform_edt(~valid, return_distances=False, return_indices=True)
        working[~valid] = working[tuple(nearest[:, ~valid])]
    return working, valid
