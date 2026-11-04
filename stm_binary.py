"""Threshold measured STM pixels and locate 8-connected regions in image coordinates.

A retained region contributes one geometric centroid, irrespective of internal
intensity peaks.  This is an image feature definition, not an atom position.
"""
from __future__ import annotations

from numbers import Integral

import numpy as np
from scipy import ndimage as ndi


def binary_detection(image, valid_mask=None, exclude_regions_px=(),
                     threshold_percent=75., polarity="bright", min_area=4,
                     max_area=400):
    """Return threshold mask, accepted (x, y) centers, areas, and provenance.

    The normalization uses only finite, measured, non-excluded pixels.  It
    matches the display's 2/98 percentile convention with a min/max fallback
    for sparse features.  Border regions and regions within one pixel of an
    invalid/excluded pixel are omitted from the center measurements.
    """
    try:
        threshold = float(threshold_percent)
    except (TypeError, ValueError) as exc:
        raise ValueError("二值化阈值必须是 0 到 100 的有限数值") from exc
    if not np.isfinite(threshold) or not 0 <= threshold <= 100:
        raise ValueError("二值化阈值必须是 0 到 100 的有限数值")
    if polarity not in ("bright", "dark"):
        raise ValueError("二值化极性必须是 bright 或 dark")
    for area in (min_area, max_area):
        if isinstance(area, (bool, np.bool_)) or not isinstance(area, Integral) or area <= 0:
            raise ValueError("连通区域面积上下限必须是正整数")
    if min_area > max_area:
        raise ValueError("连通区域最小面积不能大于最大面积")

    arr = np.asarray(image, dtype=np.float64)
    if arr.ndim != 2 or min(arr.shape) < 2:
        raise ValueError("二值化输入必须是宽高至少为 2 的二维图像")
    measured = np.isfinite(arr)
    if valid_mask is not None:
        supplied = np.asarray(valid_mask, dtype=bool)
        if supplied.shape != arr.shape:
            raise ValueError("有效像素掩膜尺寸与图像不一致")
        measured &= supplied
    valid = measured.copy()
    for region in exclude_regions_px:
        coords = np.asarray(region, dtype=float)
        if coords.shape != (4,) or not np.isfinite(coords).all():
            raise ValueError("排除区域必须是四个有限的像素坐标")
        x0, y0, x1, y1 = coords
        left, top = max(0, int(np.ceil(x0))), max(0, int(np.ceil(y0)))
        right = min(arr.shape[1], int(np.floor(x1)) + 1)
        bottom = min(arr.shape[0], int(np.floor(y1)) + 1)
        if left < right and top < bottom:
            valid[top:bottom, left:right] = False
    if not valid.any():
        raise ValueError("没有可用于二值化定位的有效测量像素")

    values = arr[valid]
    lo, hi = np.percentile(values, (2, 98))
    span = float(values.max() - values.min())
    normalization = "percentile_2_98"
    if hi - lo < .01 * span or hi <= lo:
        lo, hi = float(values.min()), float(values.max())
        normalization = "minmax_sparse"
    lo, hi = float(lo), float(hi)
    mask = np.zeros(arr.shape, dtype=bool)
    normalized = np.zeros(arr.shape, dtype=float)
    raw_threshold = lo + threshold / 100. * (hi - lo)
    if hi > lo:
        normalized[valid] = np.clip((values - lo) / (hi - lo) * 100., 0., 100.)
        mask[valid] = normalized[valid] >= threshold if polarity == "bright" else normalized[valid] <= threshold
    else:
        # A flat image has no local feature, including at threshold endpoints.
        normalization = "constant"

    connectivity = np.ones((3, 3), dtype=bool)
    labels, count = ndi.label(mask, structure=connectivity)
    ids = np.arange(1, count + 1)
    areas_all = np.bincount(labels.ravel(), minlength=count + 1)[1:]
    area_ok = (areas_all >= min_area) & (areas_all <= max_area)
    # border_value includes the unmeasured space just beyond the image edge.
    unsafe = ndi.binary_dilation(~valid, structure=connectivity, border_value=1)
    touched = np.unique(labels[unsafe])
    boundary_ok = ~np.isin(ids, touched)
    accepted = area_ok & boundary_ok
    kept_ids = ids[accepted]
    if len(kept_ids):
        centers_yx = np.asarray(ndi.center_of_mass(mask, labels, kept_ids), dtype=float)
        points = centers_yx[:, ::-1].copy()
    else:
        points = np.empty((0, 2), dtype=float)
    report = {
        "method": "threshold_8_connected_geometric_centroid",
        "analysis_source": "input_analysis_array",
        "threshold_percent": threshold,
        "raw_threshold": float(raw_threshold),
        "raw_threshold_units": "same_as_analysis_image",
        "polarity": polarity,
        "min_area": int(min_area),
        "max_area": int(max_area),
        "area_units": "px^2",
        "normalization": normalization,
        "normalization_low": lo,
        "normalization_high": hi,
        "normalization_percentiles": [2, 98],
        "normalization_range": [0, 100],
        "valid_pixels": int(valid.sum()),
        "invalid_pixels": int((~measured).sum()),
        "excluded_pixels": int((measured & ~valid).sum()),
        "foreground_pixels": int(mask.sum()),
        "regions_total": int(count),
        "regions_accepted": int(accepted.sum()),
        "rejected_area": int((~area_ok).sum()),
        "rejected_boundary_invalid": int((area_ok & ~boundary_ok).sum()),
        "connectivity": 8,
        "invalid_neighbor_radius_px": 1,
        "coordinate_convention": "x=column/right, y=row/down",
        "image_shape": list(arr.shape),
    }
    return {"mask": mask, "normalized": normalized, "points": points,
            "areas": areas_all[accepted].astype(int), "report": report}
