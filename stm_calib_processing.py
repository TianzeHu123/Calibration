"""Prepare an analysis copy using STM Workbench's verified Gwyddion workflow."""
from __future__ import annotations

import numpy as np

from stm_workbench.gwyddion_processing import METHODS, SCAR_DEFAULTS, apply_recipe


def _integer(value, label):
    try:
        number = float(value)
    except (TypeError, ValueError):
        raise ValueError(f"{label}必须为整数") from None
    if isinstance(value, bool) or not np.isfinite(number) or not number.is_integer():
        raise ValueError(f"{label}必须为整数")
    return int(number)


def prepare_calibration_image(image_data, values):
    """Preserve source samples and exclude scar replacements from point centres."""
    method = values.get("processing_method", "raw")
    raw = image_data["read_image"]
    valid = np.asarray(image_data["valid_mask"], dtype=bool)
    if method == "raw":
        recipe = {"method": "raw"}
        result = image_data["analysis_image"].copy()
        empty = np.zeros(raw.shape, dtype=bool)
        report = dict(method="raw", source_id="raw", steps=[], shape_preserved=True,
                      xy_resampled=False, scar_pixel_count=0, scar_fraction=0.0,
                      scar_mask=empty, scar_positive_mask=empty.copy(), scar_negative_mask=empty.copy())
    else:
        if method not in METHODS:
            raise ValueError(f"未知的校准图像处理方法：{method}")
        if not np.isfinite(raw).all():
            raise ValueError("Gwyddion 三步流程暂不处理含缺失像素的图像；请选择原图，或先截取全部有效的矩形区域。")
        recipe = {"method": method, "scan_axis": "rows",
                  "row_degree": _integer(values.get("row_degree", 1), "逐线多项式阶数"),
                  "scar_positive_enabled": True, "scar_negative_enabled": True,
                  "scar_positive_iterations": 1, "scar_negative_iterations": 1}
        for key, default in SCAR_DEFAULTS.items():
            value = values.get(key, default)
            if key in ("scar_min_length", "scar_max_width"):
                value = _integer(value, "划痕长度和宽度")
            else:
                try:
                    value = float(value)
                except (TypeError, ValueError):
                    raise ValueError("划痕阈值必须为有限正数") from None
            recipe[key] = value
        result, report = apply_recipe(raw, recipe)
        if result.shape != raw.shape:
            raise ValueError("图像处理改变了采样点数，不能用于已有坐标标定")
        result = result.copy()
    masks = {key: np.asarray(report[key], dtype=bool).copy()
             for key in ("scar_mask", "scar_positive_mask", "scar_negative_mask")}
    return {**image_data, "analysis_image": result,
            "point_valid_mask": valid & ~masks["scar_mask"],
            "processing_recipe": recipe, "processing_report": report, **masks}


def _mask_rle(mask):
    mask = np.asarray(mask, dtype=bool)
    changes = np.diff(np.r_[False, mask.ravel(), False].astype(np.int8))
    starts, stops = np.flatnonzero(changes == 1), np.flatnonzero(changes == -1)
    return {"encoding": "row-major start,length runs", "shape": list(mask.shape),
            "pixel_count": int(mask.sum()),
            "runs": [[int(start), int(stop - start)] for start, stop in zip(starts, stops)]}


def processing_report_for_json(data):
    """Save recipes, provenance and lossless masks without full image arrays."""
    report = {key: value for key, value in data["processing_report"].items()
              if key not in ("noise_input", "scar_mask", "scar_positive_mask", "scar_negative_mask")}
    report.update(recipe=dict(data["processing_recipe"]), shape=list(data["read_image"].shape),
                  repaired_pixels_excluded_from_local_centroids=True,
                  point_mask_policy="original valid pixels minus scar repair mask; repaired samples are not measurements")
    report.update({key: _mask_rle(data[key])
                   for key in ("scar_mask", "scar_positive_mask", "scar_negative_mask")})
    return report
