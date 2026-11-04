from __future__ import annotations

import json
import os
import sys
import queue
import threading
from datetime import datetime, timezone
from dataclasses import dataclass, replace
from pathlib import Path
from tkinter import Tk, Toplevel, Canvas, StringVar, Text, END, filedialog, messagebox, ttk

import numpy as np
from matplotlib import rcParams
from matplotlib.figure import Figure
from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg
from matplotlib.patches import Rectangle, Polygon
from matplotlib.widgets import RectangleSelector
from scipy.spatial import ConvexHull, Delaunay, QhullError
from stm_calibration import (CalibConfig, build_manual_lattice_nm, calibrate_once,
                             load_any_image, normalize_img, evaluate_forward, assess_export, detect_points)
from stm_picolith import load_picolith, write_picolith
from stm_image_io import read_stm_source, prepare_analysis_image
from stm_nonlinear import set_export_targets
from stm_calib_processing import prepare_calibration_image, processing_report_for_json
from stm_binary import binary_detection
from stm_auto_detection import auto_detection
from stm_motion_ui import MotionTools
from stm_themes import ThemeManager
from stm_target_scaling import scale_targets, fit_targets_to_canvas
from stm_ui_language import UILanguage


MODELS = {
    "自动：仿射 / 正则化二次（验证后选择）": "auto",
    "平移：整体位置偏移": "translation",
    "混合：XY平移 + X/Y独立缩放": "axis_scale",
    "相似：平移、旋转、等比例缩放": "similarity",
    "仿射：平移、旋转、X/Y缩放、剪切": "affine",
    "二次：仿射 + 平滑二维弯曲": "quadratic",
    "薄板样条 TPS（待实现）": None,
    "动态漂移 / 蠕变逆补偿（待标定）": None,
}
MIN_MATCH_FRACTION = 0.4
PROCESSING = {
    "原始数据（不处理）": "raw",
    "① 均值平面扣除": "gwyddion_plane",
    "② 平面 + 逐行多项式": "gwyddion_rows",
    "③ 完整流程 + 划痕修复（推荐）": "gwyddion_scars",
}
PROCESSING_KEYS = {"preprocessing", "row_degree", "scar_threshold_low", "scar_threshold_high",
                   "scar_min_length", "scar_max_width"}
DETECTION = {"亮峰定位（原方法）": "peaks", "二值区域中心（可调阈值）": "binary",
             "自动多算法融合": "auto"}
POLARITY = {"亮斑：高于阈值": "bright", "暗斑：低于阈值": "dark"}
DETECTION_KEYS = {"detection_method", "binary_threshold", "binary_polarity", "binary_min_area", "binary_max_area"}
IMAGE_TYPES = [("STM / 参考图", "*.jpg *.jpeg *.png *.tif *.tiff *.bmp"),
               ("NumPy 数组", "*.npy *.npz"), ("所有文件", "*.*")]
STM_TYPES = [("STM 原始文件 / 图像", "*.mi *.gwy *.gsf *.jpg *.jpeg *.png *.tif *.tiff *.bmp *.npy *.npz"),
             ("PicoView / PicoSPM 原始数据", "*.mi"),
             ("Gwyddion 数据", "*.gwy *.gsf"), *IMAGE_TYPES]


def prepare_stm_image(values):
    if not values["read_path"]:
        raise ValueError("请选择 STM 原始文件或读回图像")
    source = read_stm_source(values["read_path"], channel=values.get("channel", "auto"))
    analysis, valid = prepare_analysis_image(source)
    source_h, source_w = source["data"].shape
    frame = values.get("scan_frame") or (0, 0, source_w - 1, source_h - 1)
    x0, y0, x1, y1 = (int(v) for v in frame)
    if not (0 <= x0 < x1 < source_w and 0 <= y0 < y1 < source_h):
        raise ValueError("完整扫描区至少应有 2×2 像素，并位于原图内")
    region = np.s_[y0:y1 + 1, x0:x1 + 1]
    if not valid[region].any():
        raise ValueError("扫描区中没有有效数据，请重新选择区域")
    return dict(stm_source=source, read_image=source["data"][region],
                analysis_image=analysis[region], valid_mask=valid[region],
                scan_frame=(x0, y0, x1, y1), source_shape=source["data"].shape)


def stm_source_report(data):
    source = data["stm_source"]
    array = source["data"]
    valid = np.isfinite(array)
    # Lossless compact invalid-pixel mask; raw samples stay in the unchanged source file.
    changes = np.diff(np.r_[False, ~valid.ravel(), False].astype(np.int8))
    starts, stops = np.flatnonzero(changes == 1), np.flatnonzero(changes == -1)
    dx, dy = source["dx_nm"], source["dy_nm"]
    return {
        **{key: source[key] for key in ("source_path", "source_format", "channel_id", "title",
                                        "z_unit", "metadata", "selection_reason", "channels")},
        "native_shape": array.shape, "dx_nm_nominal": dx, "dy_nm_nominal": dy,
        "nominal_extent_nm": [dx * array.shape[1], dy * array.shape[0]]
                              if dx is not None and dy is not None else None,
        "import_orientation": {key: source["metadata"].get(key) for key in
                               ("row_order", "column_order", "import_transform", "scan_direction")},
        "calibration_units": "px", "physical_scale_used_for_shared_canvas": False,
        "invalid_pixel_count": int((~valid).sum()),
        "invalid_mask": {"encoding": "row-major start,length runs", "shape": array.shape,
                         "runs": [[int(a), int(b - a)] for a, b in zip(starts, stops)]},
        "analysis": "separate finite working copy; invalid neighborhoods excluded from spot detection; no geometric resampling",
    }


def finite(value, label):
    try:
        number = float(value)
    except (TypeError, ValueError):
        raise ValueError(f"请填写{label}") from None
    if not np.isfinite(number):
        raise ValueError(f"{label}必须是有限数值")
    return number


def positive(value, label):
    number = finite(value, label)
    if number <= 0:
        raise ValueError(f"{label}必须大于 0")
    return number


@dataclass
class CoordinateMap:
    """XML native coordinates <-> image (x, y) pixel centres."""
    pixels_per_native: np.ndarray
    origin_px: np.ndarray
    y_sign: float
    nm_per_native: np.ndarray | None = None
    nm_per_pixel: np.ndarray | None = None

    def to_pixels(self, points):
        return (np.asarray(points) * self.pixels_per_native
                * [1, self.y_sign] + self.origin_px)

    def to_native(self, points):
        return ((np.asarray(points) - self.origin_px) * [1, self.y_sign]
                / self.pixels_per_native)


def prepare_target(values, pattern, mapping, plan_px, colors, shape, *, require_in_bounds=True):
    path = values.get("target_path", "")
    target_pattern = (load_picolith(path,
                       anchor="center" if values["anchor"] == "中心点" else "first",
                       row_axis="x" if values["row_axis"] == "Row 沿 X" else "y")
                      if path else pattern)
    original = mapping.to_pixels(target_pattern.points) if path else plan_px.copy()
    scale = positive(values.get("target_scale", "100"), "目标缩放比例 (%)") / 100
    target_px = scale_targets(original, scale)
    h, w = shape
    if require_in_bounds and (np.any(target_px < 0)
            or np.any(target_px[:, 0] > w - 1) or np.any(target_px[:, 1] > h - 1)):
        raise ValueError("下次读回目标超出画布；请在‘04 新点阵’降低缩放比例或使用自动缩小")
    return dict(target_pattern=target_pattern, target_px=target_px,
                original_target_px=original.copy(),
                target_adjustment={"scale": scale, "center_px": (original.min(axis=0) + original.max(axis=0)) / 2,
                                   "original_span_px": np.ptp(original, axis=0),
                                   "scaled_span_px": np.ptp(target_px, axis=0)},
                target_colors=target_pattern.color_indices if path else colors)


def check_target_export(data, precision):
    """Preview the same native-coordinate rounding used by XML export."""
    fit = dict(data["fit"])
    commands = fit["corrected_points"]
    integer = precision == "整数（匹配现有样例）"
    actual = (data["mapping"].to_pixels(np.round(data["mapping"].to_native(commands)))
              if integer else commands)
    step = np.abs(data["mapping"].pixels_per_native) if integer else None
    check = assess_export(fit, actual, quantization_step_px=step)
    h, w = data["read_image"].shape
    for points in (commands, actual):
        if np.any(points < 0) or np.any(points[:, 0] > w - 1) or np.any(points[:, 1] > h - 1):
            check["blockers"].append("补偿或取整坐标超出扫描范围；请缩小目标")
    check["blockers"] = list(dict.fromkeys(check["blockers"]))
    check["allowed"] = not check["blockers"]
    fit.update(export_allowed=check["allowed"], export_blockers=check["blockers"])
    return {**data, "fit": fit, "target_export_check": check, "checked_export_precision": precision}


def processing_values(values):
    return {**values, "processing_method": PROCESSING[values.get("preprocessing", "原始数据（不处理）")]}


def detection_values(values):
    method = DETECTION[values.get("detection_method", "亮峰定位（原方法）")]
    if method == "peaks":
        return {"detection_method": method}
    threshold = finite(values.get("binary_threshold", "70"), "二值化阈值")
    if not 0 <= threshold <= 100:
        raise ValueError("二值化阈值必须在 0–100 之间")
    areas = []
    for key, default in (("binary_min_area", "20"), ("binary_max_area", "400")):
        area = positive(values.get(key, default), "连通区域面积 (px)")
        if not area.is_integer():
            raise ValueError("连通区域面积必须为正整数像素")
        areas.append(int(area))
    if areas[0] > areas[1]:
        raise ValueError("最小区域面积不能大于最大区域面积")
    return dict(detection_method=method,
                binary_threshold=threshold,
                binary_polarity=POLARITY[values.get("binary_polarity", "亮斑：高于阈值")],
                binary_min_area=areas[0], binary_max_area=areas[1])


def attach_detection(data, values):
    data = {key: value for key, value in data.items() if key != "binary_error"}
    data.update(binary_detection=None, auto_detection=None)
    options = detection_values(values)
    cfg = data.get("cfg") or CalibConfig(scan_shape=data["analysis_image"].shape,
              valid_mask=data["point_valid_mask"],
              exclude_regions_px=tuple(tuple(r) for r in values.get("exclude_regions_px", ())))
    if options["detection_method"] in {"binary", "auto"}:
        detector = auto_detection if options["detection_method"] == "auto" else binary_detection
        detected = detector(data["analysis_image"], data["point_valid_mask"],
                   cfg.exclude_regions_px, options["binary_threshold"], options["binary_polarity"],
                   options["binary_min_area"], options["binary_max_area"])
        return {**data, options["detection_method"] + "_detection": detected,
                "detected_read": detected["points"]}
    updated = {**data, "binary_detection": None}
    updated.pop("detected_read", None)
    return updated


def prepare_inputs(values):
    if not values["read_path"]:
        raise ValueError("请选择 STM 读回图像")
    if not values["plan_path"]:
        raise ValueError("请选择 PicoLITH XML；手动点阵也需要它提供操作参数模板")
    model = MODELS[values["model"]]
    if model is None:
        raise ValueError("该扭曲模型尚未实现，请选择已实现的扭曲类型")
    image_data = prepare_calibration_image(prepare_stm_image(values), processing_values(values))
    read_image = image_data["read_image"]
    h, w = read_image.shape
    pattern = load_picolith(values["plan_path"],
                           anchor="center" if values["anchor"] == "中心点" else "first",
                           row_axis="x" if values["row_axis"] == "Row 沿 X" else "y")
    shared_canvas = values.get("coordinate_mode", "共用 512×512 画布（默认）") == "共用 512×512 画布（默认）"
    if shared_canvas:
        # The user supplies the shared field of view; no physical nm unit is inferred.
        mapping = CoordinateMap(np.array([w - 1, h - 1]) / 511, np.zeros(2), 1.0)
    else:
        scan_nm = np.array([positive(values["scan_w"], "STM 扫描宽度 (nm)"),
                            positive(values["scan_h"], "STM 扫描高度 (nm)")])
        pixel_nm = scan_nm / [w, h]
        if values["xml_units"] == "原生坐标就是 nm":
            scale = np.ones(2)
        elif values["xml_units"] == "用点阵计划尺寸换算":
            span = np.ptp(pattern.points, axis=0)
            if np.any(span <= 0):
                raise ValueError("单点或单行阵列不能由宽高推算比例，请直接输入换算比例")
            scale = np.array([positive(values["plan_w"], "原 XML 点阵宽度 (nm)"),
                              positive(values["plan_h"], "原 XML 点阵高度 (nm)")]) / span
        elif values["xml_units"] == "直接输入 nm / 原生单位":
            scale = np.array([positive(values["scale_x"], "X 换算比例"),
                              positive(values["scale_y"], "Y 换算比例")])
        else:
            raise ValueError("自定义模式需要选择 XML 与 nm 的换算方式")
        mapping = CoordinateMap(scale / pixel_nm,
                                np.array([finite(values["origin_x"], "XML 原点位置 X"),
                                          finite(values["origin_y"], "XML 原点位置 Y")]),
                                -1.0 if values["y_axis"] == "向上" else 1.0,
                                nm_per_native=scale, nm_per_pixel=pixel_nm)
    if values["mode"] == "手动点阵（nm）":
        if shared_canvas:
            raise ValueError("手动输入 nm 点阵时，请在高级设置选择自定义 nm 换算；文件模式不需要尺寸")
        points_nm = build_manual_lattice_nm(
            pitch_nm=(positive(values["pitch_x"], "X 间距"), positive(values["pitch_y"], "Y 间距")),
            size_nm=(positive(values["size_x"], "手动宽度"), positive(values["size_y"], "手动高度")),
            angle_deg=finite(values["angle"], "旋转角度"),
            phase_nm=(finite(values["phase_x"], "起点 X"), finite(values["phase_y"], "起点 Y")),
        )
        native_points = points_nm / mapping.nm_per_native
        colors = [pattern.color_indices[0]] * len(native_points)
    else:
        native_points = pattern.points
        colors = pattern.color_indices
    plan_px = mapping.to_pixels(native_points)
    if not np.isfinite(plan_px).all() or not len(plan_px):
        raise ValueError("计划坐标为空或包含无效数值")
    if np.any(plan_px < 0) or np.any(plan_px[:, 0] > w - 1) or np.any(plan_px[:, 1] > h - 1):
        raise ValueError("计划点超出画布；默认 XML 范围为 0–511。其他坐标约定可在高级设置中调整")
    reference = load_any_image(values["reference_path"]) if values["reference_path"] else None
    if reference is not None and not np.isfinite(reference).all():
        raise ValueError("可选参考图含无效像素，请使用普通图片作视觉对照；原始 STM 数据请在 STM 输入区读取")
    minimum = positive(values["min_matches"], "最少匹配点数")
    if not minimum.is_integer():
        raise ValueError("最少匹配点数必须是整数")
    plan_center = plan_px.mean(axis=0)
    read_center = values.get("read_center_px")
    if read_center is not None:
        read_center = np.asarray(read_center, dtype=float)
        if (read_center.shape != (2,) or not np.isfinite(read_center).all()
                or np.any(read_center < 0) or read_center[0] > w - 1 or read_center[1] > h - 1):
            raise ValueError("读回中心必须位于 STM 图像内，请重新点选")
    cfg = CalibConfig(scan_shape=(h, w),
                      valid_mask=image_data["point_valid_mask"],
                      distortion_type=model,
                      min_matches=int(minimum),
                      min_match_fraction=MIN_MATCH_FRACTION,
                      plan_center_px=tuple(plan_center) if read_center is not None else None,
                      read_center_px=tuple(read_center) if read_center is not None else None,
                      exclude_regions_px=tuple(tuple(r) for r in values.get("exclude_regions_px", ())),
                      **detection_values(values),
                      ransac_residual=positive(values.get("inlier_tolerance", "1.8"), "内点容差 (px)"),
                      nearest_match_maxdist=positive(values["match_radius"], "匹配半径 (px)"))
    return dict(**image_data, pattern=pattern, mapping=mapping, colors=colors,
                **prepare_target(values, pattern, mapping, plan_px, colors, (h, w)),
                plan_px=plan_px, reference=reference, cfg=cfg, shared_canvas=shared_canvas,
                plan_center=plan_center, read_center=read_center,
                source_paths={key: values.get(key, "") for key in ("read_path", "plan_path", "target_path", "reference_path")},
                exclude_regions_px=values.get("exclude_regions_px", ()))


def json_ready(value):
    """Keep numerical model/report data portable without non-standard NaN values."""
    if isinstance(value, np.ndarray):
        return json_ready(value.tolist())
    if isinstance(value, np.generic):
        return json_ready(value.item())
    if isinstance(value, dict):
        return {str(k): json_ready(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [json_ready(v) for v in value]
    if isinstance(value, float) and not np.isfinite(value):
        return None
    return value


def calibration_report(data, export_check=None, exported_native=None, precision=None):
    result, mapping = data["fit"], data["mapping"]
    return json_ready({
        "schema_version": 1, "created_utc": datetime.now(timezone.utc).isoformat(),
        "purpose": "STM command-to-read precompensation; not physical validation",
        "source_paths": data["source_paths"],
        "stm_source": stm_source_report(data),
        "image_processing": processing_report_for_json(data),
        "point_detection": ({**data["auto_detection"]["report"],
                             "point_support": data["auto_detection"]["point_support"],
                             "review_support": data["auto_detection"]["review_support"],
                             "points_px": data["auto_detection"]["points"].tolist(),
                             "review_points_px": data["auto_detection"]["review_points"].tolist()}
                            if data.get("auto_detection") is not None else
                            {"method": "binary", **data["binary_detection"]["report"]}
                            if data.get("binary_detection") is not None else {"method": "peaks"}),
        "coordinates": {"model": "cropped-image pixel centres, x-right/y-down",
                        "native": "shared 0..511 canvas" if data["shared_canvas"] else "custom XML coordinates",
                        "source_shape": data["source_shape"], "scan_frame_inclusive": data["scan_frame"],
                        "pixels_per_native": mapping.pixels_per_native, "origin_px": mapping.origin_px,
                        "y_sign": mapping.y_sign, "nm_per_native": mapping.nm_per_native},
        "exclude_regions_px": data["exclude_regions_px"],
        "centers": {"plan_px": result["plan_center"], "read_px": result["read_center"],
                    "locked": result["center_locked"]},
        "requested_model": result.get("requested_model"), "selected_model": result.get("selected_model"),
        "model_data": result.get("model_data"), "validation": result.get("validation", {}),
        "fit_rmse_px": result["rmse_px"], "match_fraction": result["match_fraction"],
        "matching_settings": {"inlier_tolerance_px": data["cfg"].ransac_residual,
                              "match_radius_px": data["cfg"].nearest_match_maxdist,
                              "minimum_match_fraction": data["cfg"].min_match_fraction},
        "plan_points_px": data["plan_px"], "read_points_px": result["read_points"],
        "desired_target_points_px": result.get("target_points", data["plan_px"]),
        "original_target_points_px": data.get("original_target_px", data["target_px"]),
        "target_adjustment": data.get("target_adjustment", {"scale": 1.0}),
        "target_export_preview": data.get("target_export_check"),
        "inlier_plan_indices": result["inlier_plan_indices"],
        "inlier_read_indices": result["inlier_read_indices"],
        "missing_plan_indices": result["missing_plan_indices"],
        "export_allowed": result.get("export_allowed", True),
        "export_blockers": result.get("export_blockers", []),
        "corrected_points_px": result["corrected_points"],
        "exported_native_points": exported_native, "export_precision": precision,
        "quantized_export_check": export_check,
        "physical_write_read_validated": False,
    })


class STMApp:
    def __init__(self, theme_preferences=None):
        self.root = Tk()
        self.root.title("STM → PicoLITH · 读回校准与新点阵补偿")
        self.ui = UILanguage(self.root)
        self.log_messages = []
        width = min(1320, self.root.winfo_screenwidth() - 80)
        height = min(900, self.root.winfo_screenheight() - 100)
        self.root.geometry(f"{max(1060, width)}x{max(730, height)}")
        self.root.minsize(1060, 730)
        # Appearance has its own persistence and never enters calibration values.
        app_folder = Path(sys.executable).parent if getattr(sys, "frozen", False) else Path(__file__).parent
        self.theme = ThemeManager(self.root, preferences_path=(theme_preferences if theme_preferences is not None
                                                               else app_folder / "STM_appearance.json"))
        defaults = {
            "read_path": "", "plan_path": "", "target_path": "", "reference_path": "", "channel": "auto",
            "target_scale": "100",
            "coordinate_mode": "共用 512×512 画布（默认）",
            "scan_w": "", "scan_h": "", "mode": "PicoLITH 文件",
            "xml_units": "请选择换算方式", "plan_w": "", "plan_h": "",
            "scale_x": "1", "scale_y": "1", "origin_x": "0", "origin_y": "0",
            "y_axis": "向下", "anchor": "首点", "row_axis": "Row 沿 Y",
            "pitch_x": "40", "pitch_y": "40", "size_x": "280", "size_y": "280",
            "phase_x": "100", "phase_y": "100", "angle": "0",
            "model": "自动：仿射 / 正则化二次（验证后选择）", "match_radius": "6",
            "min_matches": "3", "inlier_tolerance": "1.8",
            "preprocessing": "③ 完整流程 + 划痕修复（推荐）", "row_degree": "1",
            "scar_threshold_low": "0.25", "scar_threshold_high": "0.666",
            "scar_min_length": "16", "scar_max_width": "4",
            "detection_method": "亮峰定位（原方法）", "binary_threshold": "70",
            "binary_polarity": "亮斑：高于阈值", "binary_min_area": "20", "binary_max_area": "400",
            "export_precision": "整数（匹配现有样例）",
        }
        self.values = {k: StringVar(value=v) for k, v in defaults.items()}
        self.messages = queue.Queue()
        self.result = None
        self.busy = False
        self.preview_data = None
        self.target_load_error = None
        self.resetting_target_scale = False
        self.read_center = None
        self.picking_center = False
        self.scan_frame = None
        self.exclude_regions = []
        self.source_data = None
        self.source_load_after = None
        self.source_load_pending = False
        self.detection_after = None
        self.detection_running = False
        self.channel_keys = {"自动：优先高度正向": "auto"}
        self.channel_choice = StringVar(value="自动：优先高度正向")
        self.source_info = StringVar(value="选择 STM 文件后自动读取；无需先选择 XML。")
        self.build_ui()
        # Diagnostics and pre-motion keep their own state: neither may refit
        # calibration, shift its clicked centre, or move a new target silently.
        self.motion_tools = MotionTools(self, STM_TYPES)
        self.build_navigation()
        self.theme.on_change = self.theme_changed
        self.theme.apply(self.theme.name)
        for key, variable in self.values.items():
            variable.trace_add("write", lambda *_args, name=key: self.input_changed(name))
        self.ui.attach()
        for figure, _axis, canvas in self.plots.values():
            self.ui.register_figure(figure, canvas)
        for figure, _axes, canvas, _panel in (self.motion_tools.drift_plot, self.motion_tools.pre_plot):
            self.ui.register_figure(figure, canvas)
        self.ui.on_change = self.language_changed
        self.compact_layout = None
        self.root.bind("<Configure>", self.resize_layout, add="+")
        self.root.bind("<Escape>", lambda event: self.cancel_center_pick())
        self.root.after(100, self.poll)

    def entry(self, parent, key, label, row):
        ttk.Label(parent, text=label).grid(row=row, column=0, sticky="w", padx=5, pady=5)
        ttk.Entry(parent, textvariable=self.values[key], width=14).grid(
            row=row, column=1, sticky="we", padx=5, pady=5)

    def combo(self, parent, key, label, choices, row):
        ttk.Label(parent, text=label).grid(row=row, column=0, sticky="w", padx=5, pady=5)
        box = ttk.Combobox(parent, textvariable=self.values[key], values=choices,
                           state="readonly", width=27)
        box.grid(row=row, column=1, sticky="we", padx=5, pady=5)
        return box

    def build_ui(self):
        rcParams["font.sans-serif"] = ["Microsoft YaHei", "SimHei", "DejaVu Sans"]
        rcParams["axes.unicode_minus"] = False
        header = ttk.Frame(self.root, padding=(18, 12), style="Header.TFrame")
        header.pack(fill="x")
        self.brand_mark = Canvas(header, width=52, height=52, highlightthickness=0)
        self.brand_mark.pack(side="left", padx=(0, 12))
        brand = ttk.Frame(header, style="Header.TFrame")
        brand.pack(side="left")
        eyebrow = ttk.Frame(brand, style="Header.TFrame")
        eyebrow.pack(anchor="w")
        ttk.Label(eyebrow, text="STM / PATTERN CONTROL", style="Eyebrow.TLabel").pack(side="left")
        self.author_mark = ttk.Label(eyebrow, text="Tianze", style="Subtitle.TLabel", font=("Segoe UI", 9))
        self.author_mark.pack(side="left", padx=(14, 0))
        ttk.Label(brand, text="读回校准工作台", style="Title.TLabel").pack(anchor="w")
        skin = ttk.Frame(header, style="Header.TFrame")
        skin.pack(side="right")
        ttk.Label(skin, text="界面皮肤 / APPEARANCE", style="Subtitle.TLabel").pack(anchor="w", pady=(0, 5))
        self.theme_choice = StringVar(value=self.theme.name)
        self.theme_selector = ttk.Combobox(skin, textvariable=self.theme_choice, values=self.theme.names,
                                           width=17, state="readonly")
        self.theme_selector.pack()
        self.theme_selector.bind("<<ComboboxSelected>>", lambda _event: self.theme.apply(self.theme_choice.get()))
        language = ttk.Frame(header, style="Header.TFrame")
        language.pack(side="right", padx=(0, 14))
        ttk.Label(language, text="语言 / LANGUAGE", style="Subtitle.TLabel").pack(anchor="w", pady=(0, 5))
        self.language_choice = StringVar(value="中文")
        self.language_selector = ttk.Combobox(language, textvariable=self.language_choice,
                                             values=("中文", "English"), width=9, state="readonly")
        self.language_selector._stm_no_translate = True
        self.language_selector.pack()
        self.language_selector.bind("<<ComboboxSelected>>", lambda _event: self.ui.set_language(
            "en" if self.language_choice.get() == "English" else "zh"))
        self.header_rule = Canvas(self.root, height=3, highlightthickness=0)
        self.header_rule.pack(fill="x", padx=16, pady=(0, 10))
        self.header_rule.bind("<Configure>", lambda _event: self.draw_brand())
        main = ttk.Panedwindow(self.root, orient="horizontal")
        main.pack(fill="both", expand=True, padx=16)
        left, right = ttk.Frame(main, width=460), ttk.Frame(main)
        main.add(left, weight=0)
        main.add(right, weight=1)
        self.input_navigation = ttk.Frame(left, padding=(0, 0, 0, 8))
        self.input_navigation.pack(fill="x")
        tabs = ttk.Notebook(left, style="Shell.TNotebook")
        tabs.pack(fill="both", expand=True)
        self.input_tabs = tabs
        panels = []
        for title in ["输入", "图像处理", "点定位", "高级（可选）", "手动点阵", "新点阵补偿"]:
            page = ttk.Frame(tabs)
            tabs.add(page, text=title)
            if title == "新点阵补偿":
                self.target_page = page
            area = Canvas(page, highlightthickness=0, width=420)
            scroll = ttk.Scrollbar(page, orient="vertical", command=area.yview)
            area.configure(yscrollcommand=scroll.set)
            scroll.pack(side="right", fill="y")
            area.pack(side="left", fill="both", expand=True)
            panel = ttk.Frame(area, padding=8)
            window = area.create_window((0, 0), window=panel, anchor="nw")
            panel.bind("<Configure>", lambda event, c=area: c.configure(scrollregion=c.bbox("all")))
            area.bind("<Configure>", lambda event, c=area, item=window: c.itemconfigure(item, width=event.width))
            panel.columnconfigure(1, weight=1)
            panels.append(panel)
        inputs, processing, detection, coordinates, manual, new_target = panels
        self.combo(detection, "detection_method", "定位方法", list(DETECTION), 0)
        self.combo(detection, "binary_polarity", "前景区域", list(POLARITY), 1)
        self.entry(detection, "binary_threshold", "阈值 / 自动参考值 (0–100)", 2)
        self.binary_slider = ttk.Scale(detection, from_=0, to=100,
             variable=self.values["binary_threshold"],
             command=lambda value: self.values["binary_threshold"].set(f"{float(value):.1f}"))
        self.binary_slider.grid(row=3, column=0, columnspan=2, sticky="we", padx=5, pady=10)
        self.entry(detection, "binary_min_area", "最小区域面积 (px²)", 4)
        self.entry(detection, "binary_max_area", "最大区域面积 (px²)", 5)
        ttk.Label(detection, text="选择 Current (Trace) 后可用‘自动多算法融合’：多阈值区域＋多尺度亮/暗斑互相补充；右侧显示‘自动识别’。\n阈值按强度归一化到 0–100，不是原始电流。自动模式围绕参考值扫描阈值；面积范围也用于估计亮斑尺度。",
                  wraplength=390).grid(row=6, column=0, columnspan=2, sticky="w", padx=5, pady=8)
        self.detection_info = StringVar(value="二值化未启用；原亮峰法保留。")
        ttk.Label(detection, textvariable=self.detection_info, wraplength=390).grid(row=7, column=0, columnspan=2, sticky="w", padx=5, pady=8)
        ttk.Label(detection, text="修复像素、无效像素和屏蔽区不作为测量。缺失点不会补成观测点。调阈值或切换定位方法保留手选中心并使旧拟合失效；切换亮/暗后需重选中心。",
                  wraplength=390).grid(row=8, column=0, columnspan=2, sticky="w", padx=5, pady=8)
        self.combo(processing, "preprocessing", "处理方案", list(PROCESSING), 0)
        ttk.Label(processing, text="读取 → 均值平面扣除 → 逐行多项式 → 检测正负水平划痕并用 Laplace 修复。\n处理图用于点识别；原始数组、图像尺寸和 XY 坐标保留。",
                  wraplength=390).grid(row=1, column=0, columnspan=2, sticky="w", padx=5, pady=8)
        self.combo(processing, "row_degree", "逐行多项式阶数", ["0", "1", "2", "3"], 2)
        self.entry(processing, "scar_threshold_low", "划痕软阈值", 3)
        self.entry(processing, "scar_threshold_high", "划痕硬阈值", 4)
        self.entry(processing, "scar_min_length", "最短划痕长度 (px)", 5)
        self.entry(processing, "scar_max_width", "最大划痕宽度 (px)", 6)
        ttk.Label(processing, text="默认亮、暗划痕各检测 1 次，不开启高斯平滑。修复像素会从点中心测量中排除。原图、处理图和划痕掩膜可在右侧切换比较。\n使用本机 Gwyddion 64 位计算库；未安装或数据含缺失像素时会明确报错，可选择原始数据或有效扫描区。",
                  wraplength=390).grid(row=7, column=0, columnspan=2, sticky="w", padx=5, pady=10)
        ttk.Button(processing, text="执行处理 / 预览", command=lambda: self.start(False)).grid(row=8, column=0, columnspan=2, sticky="w", padx=5)
        for row, key, title in [(0, "read_path", "STM 原始文件 / 图像（必填）"),
                                (6, "plan_path", "本次实际写入 XML（与读回图对应）")]:
            ttk.Label(inputs, text=title).grid(row=row, column=0, columnspan=2, sticky="w", pady=(10, 3))
            ttk.Entry(inputs, textvariable=self.values[key], width=37).grid(row=row + 1, column=0, columnspan=2, sticky="we")
            buttons = ttk.Frame(inputs)
            buttons.grid(row=row + 2, column=0, columnspan=2, sticky="w")
            ttk.Button(buttons, text="选择文件", command=lambda k=key: self.pick(k)).pack(side="left", pady=3)
            if key == "read_path":
                self.read_button = ttk.Button(buttons, text="读取 STM", command=self.load_stm)
                self.read_button.pack(side="left", padx=5)
        ttk.Label(inputs, text="数据通道").grid(row=3, column=0, sticky="w", pady=4)
        self.channel_selector = ttk.Combobox(inputs, textvariable=self.channel_choice,
                                            values=list(self.channel_keys), state="readonly", width=31)
        self.channel_selector.grid(row=3, column=1, sticky="we", pady=4)
        self.channel_selector.bind("<<ComboboxSelected>>", self.select_channel)
        ttk.Label(inputs, textvariable=self.source_info, wraplength=390).grid(row=4, column=0, columnspan=2, sticky="w", pady=5)
        ttk.Label(inputs, text="默认共用 512×512 画布\n选择以上两个文件即可，无需填写尺寸。",
                  font=("Microsoft YaHei UI", 11, "bold"), wraplength=385).grid(row=13, column=0, columnspan=2, sticky="w", pady=12)
        ttk.Label(inputs, text="先用本次实际写入 XML 与读回图建立校准。拟合完成后，到“新点阵补偿”导入正式点阵。\n可选参考图及特殊坐标设置在“高级”页。",
                  wraplength=385).grid(row=14, column=0, columnspan=2, sticky="w", pady=5)
        ttk.Label(inputs, text="支持 PicoView .mi、Gwyddion .gwy / .gsf，以及 JPG / PNG / TIFF 等图片。\n原始数据保留采样点与无效像素；标称尺寸只供核对。图片有边框时框定完整扫描区，标尺文字另行屏蔽。",
                  wraplength=390).grid(row=15, column=0, columnspan=2, sticky="w", pady=8)
        region_buttons = ttk.Frame(inputs)
        region_buttons.grid(row=16, column=0, columnspan=2, sticky="w")
        ttk.Button(region_buttons, text="框定完整扫描区", command=lambda: self.select_region("frame")).pack(side="left")
        ttk.Button(region_buttons, text="添加屏蔽区", command=lambda: self.select_region("exclude")).pack(side="left", padx=3)
        ttk.Button(region_buttons, text="重置区域", command=self.reset_regions).pack(side="left")
        self.region_info = StringVar(value="扫描区：整幅原图；屏蔽区：0")
        ttk.Label(inputs, textvariable=self.region_info, wraplength=390).grid(row=17, column=0, columnspan=2, sticky="w", pady=5)
        self.combo(manual, "mode", "pattern 来源", ["PicoLITH 文件", "手动点阵（nm）"], 8)
        self.combo(inputs, "export_precision", "导出坐标", ["整数（匹配现有样例）", "小数（须确认软件支持）"], 18)
        ttk.Label(inputs, text="整数导出会四舍五入到原生坐标网格，并报告取整误差。",
                  wraplength=390).grid(row=19, column=0, columnspan=2, sticky="w", pady=8)
        ttk.Button(inputs, text="查看操作流程", command=self.show_help).grid(row=20, column=0, columnspan=2, sticky="w", pady=5)
        ttk.Label(new_target, text="② 使用已有校准补偿正式点阵", font=("Microsoft YaHei UI", 11, "bold")).grid(
            row=0, column=0, columnspan=2, sticky="w", pady=(8, 12))
        self.target_info = StringVar(value="请先完成测试点阵的拟合校准。")
        ttk.Label(new_target, textvariable=self.target_info, wraplength=390).grid(
            row=1, column=0, columnspan=2, sticky="w", pady=8)
        ttk.Label(new_target, text="新的目标点阵 XML（期望读回的坐标）").grid(
            row=2, column=0, columnspan=2, sticky="w", pady=(10, 3))
        ttk.Entry(new_target, textvariable=self.values["target_path"]).grid(
            row=3, column=0, columnspan=2, sticky="we")
        target_buttons = ttk.Frame(new_target)
        target_buttons.grid(row=4, column=0, columnspan=2, sticky="w")
        self.target_file_button = ttk.Button(target_buttons, text="导入新点阵并生成补偿…",
                                            command=self.import_target, state="disabled")
        self.target_file_button.pack(side="left", pady=3)
        ttk.Button(target_buttons, text="使用原图案", command=lambda: self.values["target_path"].set("")).pack(side="left", padx=5)
        scaling = ttk.LabelFrame(new_target, text="实际尺寸 / 等比例缩小", padding=8)
        scaling.grid(row=5, column=0, columnspan=2, sticky="ew", pady=10)
        ttk.Label(scaling, text="原始目标尺寸 (%)").grid(row=0, column=0, sticky="w")
        self.target_scale_entry = ttk.Entry(scaling, textvariable=self.values["target_scale"], width=12)
        self.target_scale_entry.grid(row=0, column=1, sticky="ew", padx=6)
        scaling.columnconfigure(1, weight=1)
        self.target_scale_button = ttk.Button(scaling, text="自动缩小至可导出范围", style="Accent.TButton",
                                              command=self.auto_scale_target, state="disabled")
        self.target_scale_button.grid(row=1, column=0, columnspan=2, sticky="ew", pady=(8, 5))
        self.target_scale_reset = ttk.Button(scaling, text="恢复 100%", command=lambda: self.values["target_scale"].set("100"))
        self.target_scale_reset.grid(row=2, column=0, columnspan=2, sticky="w")
        ttk.Label(scaling, text="改变实际写入尺寸；保持目标外接框中心和长宽比。默认检查 XML 0–511，包含取整。每次都从原图案缩放，不累计缩小。",
                  wraplength=370).grid(row=3, column=0, columnspan=2, sticky="w", pady=(6, 0))
        ttk.Label(new_target, text="导入后自动生成补偿，右侧“计划 / 补偿点”显示新目标与补偿坐标。检查后点击底部“导出 XML”。\n保留已有模型、标定中心与匹配，并保留新 XML 的点顺序、Colors / Operation 参数。",
                  wraplength=390).grid(row=6, column=0, columnspan=2, sticky="w", pady=8)
        ttk.Label(new_target, text="支持不同点数的 PicoLITH Point / RectArray。二次模型仍需在可靠覆盖范围内；缩小后点重合仍禁止导出。中心不可达时，仅缩小无解，需要调整目标位置；自定义 nm 模式按实际映射范围检查。",
                  wraplength=390).grid(row=7, column=0, columnspan=2, sticky="w", pady=8)
        self.combo(coordinates, "coordinate_mode", "坐标模式", ["共用 512×512 画布（默认）", "自定义 nm 换算"], 0)
        ttk.Label(coordinates, text="默认模式不读取下列 nm 尺寸、原点和轴向参数。", wraplength=390).grid(row=1, column=0, columnspan=2, sticky="w", padx=5)
        self.entry(coordinates, "scan_w", "STM 扫描宽度 (nm)", 2)
        self.entry(coordinates, "scan_h", "STM 扫描高度 (nm)", 3)
        self.combo(coordinates, "xml_units", "XML → nm", ["请选择换算方式", "原生坐标就是 nm", "用点阵计划尺寸换算", "直接输入 nm / 原生单位"], 4)
        self.entry(coordinates, "plan_w", "原 XML 点阵宽度 (nm)", 5)
        self.entry(coordinates, "plan_h", "原 XML 点阵高度 (nm)", 6)
        ttk.Label(coordinates, text="宽高指最外侧点中心的跨度；8 点对应 7 个间距。", wraplength=390).grid(row=7, column=0, columnspan=2, sticky="w", padx=5)
        self.entry(coordinates, "scale_x", "X: nm / 原生单位", 8)
        self.entry(coordinates, "scale_y", "Y: nm / 原生单位", 9)
        self.entry(coordinates, "origin_x", "XML 原点在图像中 X (px)", 10)
        self.entry(coordinates, "origin_y", "XML 原点在图像中 Y (px)", 11)
        self.combo(coordinates, "y_axis", "XML 的 Y 正方向", ["向下", "向上"], 12)
        self.combo(coordinates, "anchor", "RectArray 的 Point", ["首点", "中心点"], 13)
        self.combo(coordinates, "row_axis", "RectArray 行方向", ["Row 沿 Y", "Row 沿 X"], 14)
        ttk.Label(coordinates, text="坐标约定需与 PicoLITH 预览核对。图像左上像素中心为 (0,0)。Y 向上且 XML 原点在左下时，原点 Y 填图像高度 − 1。",
                  wraplength=395).grid(row=15, column=0, columnspan=2, sticky="w", padx=5, pady=10)
        self.entry(coordinates, "reference_path", "参考图（可选）", 16)
        reference_buttons = ttk.Frame(coordinates)
        reference_buttons.grid(row=17, column=0, columnspan=2, sticky="w", padx=5)
        ttk.Button(reference_buttons, text="选择参考图", command=lambda: self.pick("reference_path")).pack(side="left")
        ttk.Button(reference_buttons, text="移除", command=lambda: self.values["reference_path"].set("")).pack(side="left", padx=5)
        ttk.Label(coordinates, text="参考图只供视觉对照，不参与拟合。", wraplength=390).grid(row=18, column=0, columnspan=2, sticky="w", padx=5, pady=5)
        for row, (key, label) in enumerate([
            ("pitch_x", "X 点间距 (nm)"), ("pitch_y", "Y 点间距 (nm)"),
            ("size_x", "X 计划跨度 (nm)"), ("size_y", "Y 计划跨度 (nm)"),
            ("phase_x", "起点 X (nm)"), ("phase_y", "起点 Y (nm)"), ("angle", "旋转角 (°)")]):
            self.entry(manual, key, label, row)
        ttk.Label(manual, text="点数 = floor(计划跨度 / 间距) + 1。\n若跨度不是间距的整数倍，末点不会超过计划跨度。\n起点和方向使用 XML 的坐标系，长度单位为 nm。",
                  wraplength=385).grid(row=7, column=0, columnspan=2, sticky="w", pady=12)
        self.entry(coordinates, "min_matches", "最少拟合点（另需40%覆盖）", 19)
        center_box = ttk.LabelFrame(left, text="静态校准 / 中心参考", padding=8)
        center_box.pack(fill="x", pady=(8, 0))
        center_buttons = ttk.Frame(center_box)
        center_buttons.pack(fill="x")
        self.center_button = ttk.Button(center_buttons, text="点选 / 重选读回中心", command=self.begin_center_pick)
        self.center_button.pack(side="left")
        ttk.Button(center_buttons, text="清除中心", command=self.clear_center).pack(side="left", padx=6)
        self.center_info = StringVar(value="计划中心：加载后自动显示；读回中心：未选择")
        ttk.Label(center_box, textvariable=self.center_info, wraplength=405).pack(anchor="w", pady=(5, 0))
        self.center_hint_full = "点击完整点阵的对应中心，包含缺失位置；不是可见亮点的平均位置。中心固定，默认内点残差门槛为 1.8 px；点选偏差也会计入残差。"
        self.center_hint = ttk.Label(center_box, text=self.center_hint_full, wraplength=405)
        self.center_hint.pack(anchor="w", pady=(4, 0))
        models = ttk.LabelFrame(left, text="静态校准 / 扭曲模型", padding=8)
        self.calibration_panels = (center_box, models)
        models.pack(fill="x", pady=8)
        box = ttk.Combobox(models, textvariable=self.values["model"], values=list(MODELS), state="readonly", width=44)
        box.pack(fill="x")
        box.bind("<<ComboboxSelected>>", self.model_changed)
        row = ttk.Frame(models)
        row.pack(fill="x", pady=5)
        ttk.Label(row, text="匹配半径 (px)").pack(side="left")
        ttk.Entry(row, textvariable=self.values["match_radius"], width=10).pack(side="left", padx=10)
        ttk.Label(row, text="允许约60%缺失").pack(side="left")
        row = ttk.Frame(models)
        row.pack(fill="x", pady=(0, 5))
        ttk.Label(row, text="内点容差 (px)").pack(side="left")
        ttk.Entry(row, textvariable=self.values["inlier_tolerance"], width=10).pack(side="left", padx=10)
        ttk.Label(row, text="容差增大不代表精度提高").pack(side="left")
        self.coverage_info = StringVar(value="有效匹配覆盖率至少40%；8×8点阵至少26点。")
        ttk.Label(models, textvariable=self.coverage_info, wraplength=405).pack(anchor="w")
        actions = ttk.Frame(left)
        actions.pack(fill="x", pady=(0, 8))
        self.preview_button = ttk.Button(actions, text="预览输入", command=lambda: self.start(False))
        self.preview_button.pack(side="left")
        self.run_button = ttk.Button(actions, text="拟合补偿", style="Accent.TButton", command=lambda: self.start(True))
        self.run_button.pack(side="left", padx=6)
        self.export_button = ttk.Button(actions, text="导出 XML…", command=self.export, state="disabled")
        self.export_button.pack(side="left")
        self.report_button = ttk.Button(actions, text="保存报告…", command=self.save_report, state="disabled")
        self.report_button.pack(side="left", padx=4)
        self.target_import_button = ttk.Button(left, text="② 导入新点阵并生成补偿…",
                                              command=self.import_target, state="disabled", style="Secondary.TButton")
        # Reserve fixed actions/settings before allocating space to the scrollable page.
        # Otherwise Tk can push export controls below the window at smaller heights.
        self.target_import_button.pack(side="bottom", fill="x", pady=(0, 8), before=self.input_navigation)
        actions.pack(side="bottom", fill="x", pady=(0, 8), before=self.input_navigation)
        models.pack(side="bottom", fill="x", pady=8, before=self.input_navigation)
        center_box.pack(side="bottom", fill="x", pady=(8, 0), before=self.input_navigation)
        view_bar = ttk.Frame(right, padding=(10, 0, 0, 8))
        view_bar.pack(fill="x")
        ttk.Label(view_bar, text="图像与诊断", style="Section.TLabel").pack(side="left")
        self.view_choice = StringVar()
        self.view_selector = ttk.Combobox(view_bar, textvariable=self.view_choice, state="readonly", width=22)
        self.view_selector.pack(side="right")
        self.preview_tabs = ttk.Notebook(right, style="Shell.TNotebook")
        self.preview_tabs.pack(fill="both", expand=True)
        self.plots = {}
        for name in ["STM 读回", "计划 / 补偿点", "参考图", "匹配 / 残差", "数据支持范围", "预测读回（模拟）", "原始 STM", "划痕掩膜", "二值定位", "自动识别"]:
            panel = ttk.Frame(self.preview_tabs)
            self.preview_tabs.add(panel, text=name)
            fig = Figure(figsize=(6, 5), dpi=100)
            ax = fig.add_subplot(111)
            ax.set_axis_off()
            canvas = FigureCanvasTkAgg(fig, master=panel)
            canvas.get_tk_widget().pack(fill="both", expand=True)
            self.theme.register_figure(fig, canvas)
            self.plots[name] = (fig, ax, canvas)
        self.plots["STM 读回"][1].text(.5, .55, "等待 STM 图像", ha="center", va="center",
                                      transform=self.plots["STM 读回"][1].transAxes, fontsize=19, gid="theme-placeholder")
        self.plots["STM 读回"][1].text(.5, .45, "从左侧导入 MI / GWY / GSF 或普通图片", ha="center", va="center",
                                      transform=self.plots["STM 读回"][1].transAxes, fontsize=10, gid="theme-placeholder")
        self.plots["STM 读回"][2].mpl_connect("button_press_event", self.on_center_click)
        self.plots["二值定位"][2].mpl_connect("button_press_event", self.on_center_click)
        self.plots["自动识别"][2].mpl_connect("button_press_event", self.on_center_click)
        log_frame = ttk.LabelFrame(right, text="结果与检查 / OUTPUT", padding=8)
        log_frame.pack(side="bottom", fill="x", pady=8, before=view_bar)
        self.log = Text(log_frame, height=7, wrap="word", font=("Microsoft YaHei UI", 9),
                        relief="flat", padx=8, pady=6)
        self.log.pack(fill="x")
        self.status = StringVar(value="默认 512×512 共用画布：选择 STM 图像和 pattern XML 即可。")
        ttk.Label(self.root, textvariable=self.status, style="Status.TLabel", padding=(16, 7)).pack(
            side="bottom", fill="x", before=main)

    def build_navigation(self):
        """Compact navigation keeps every existing Notebook page and select API."""
        titles = ["01 输入", "02 图像处理", "03 点定位", "高级设置",
                  "手动点阵", "04 新点阵", "漂移测量", "起点预运动"]
        self.navigation_buttons = {}
        for index, (page, title) in enumerate(zip(self.input_tabs.tabs(), titles)):
            button = ttk.Button(self.input_navigation, text=title, style="Nav.TButton",
                                command=lambda selected=page: self.input_tabs.select(selected))
            button.grid(row=index // 4, column=index % 4, sticky="ew", padx=2, pady=2)
            self.input_navigation.columnconfigure(index % 4, weight=1, uniform="navigation")
            self.navigation_buttons[page] = button
        self.input_tabs.bind("<<NotebookTabChanged>>", self.sync_navigation, add="+")
        self.view_pages = {self.preview_tabs.tab(page, "text"): page for page in self.preview_tabs.tabs()}
        self.view_selector.configure(values=list(self.view_pages))
        self.view_selector.bind("<<ComboboxSelected>>", lambda _event: self.preview_tabs.select(
            self.view_pages[self.view_choice.get()]))
        self.preview_tabs.bind("<<NotebookTabChanged>>", self.sync_navigation, add="+")
        self.sync_navigation()

    def sync_navigation(self, _event=None):
        for page, button in self.navigation_buttons.items():
            button.configure(style="NavActive.TButton" if page == self.input_tabs.select() else "Nav.TButton")
        self.view_choice.set(self.preview_tabs.tab(self.preview_tabs.select(), "text"))
        # Post-calibration target sizing and motion pages need room for their
        # own controls; hiding static controls never clears their values.
        motion_page = self.input_tabs.select() in {str(self.target_page), str(self.motion_tools.drift_page),
                                                  str(self.motion_tools.pre_page)}
        center_box, models = self.calibration_panels
        if motion_page:
            center_box.pack_forget()
            models.pack_forget()
        elif not center_box.winfo_manager():
            models.pack(side="bottom", fill="x", pady=8, before=self.input_navigation)
            center_box.pack(side="bottom", fill="x", pady=(8, 0), before=self.input_navigation)

    def theme_changed(self, name, _palette):
        self.theme_choice.set(name)
        self.draw_brand()
        self.sync_navigation()

    def language_changed(self, language):
        self.language_choice.set("English" if language == "en" else "中文")
        self.log.delete("1.0", END)
        for text in self.log_messages:
            self.log.insert(END, self.ui.text(text) + "\n")
        self.log.see(END)

    def resize_layout(self, event):
        if event.widget == self.root:
            compact = self.root.winfo_height() < 800
            if compact != self.compact_layout:
                self.compact_layout = compact
                self.center_hint.configure(text="中心按完整点阵选取，包含缺失位置。" if compact else self.center_hint_full)

    def draw_brand(self):
        """Small circuit-like accents stay outside scientific image viewports."""
        palette = self.theme.palette
        mark = self.brand_mark
        mark.configure(background=palette["panel"])
        mark.delete("all")
        mark.create_polygon(1, 1, 39, 1, 51, 13, 51, 51, 13, 51, 1, 39,
                            fill=palette["panel"], outline=palette["accent"], width=2)
        for x in (14, 25, 36):
            for y in (14, 25, 36):
                mark.create_rectangle(x - 2, y - 2, x + 2, y + 2,
                                      fill=palette["accent2"] if x == y else palette["accent"], outline="")
        rule = self.header_rule
        rule.configure(background=palette["border"])
        rule.delete("all")
        width = rule.winfo_width()
        rule.create_rectangle(0, 0, width * .30, 3, fill=palette["accent"], outline="")
        rule.create_rectangle(width * .30 + 4, 0, width * .38, 3, fill=palette["accent2"], outline="")

    def snapshot(self):
        values = {k: variable.get().strip() for k, variable in self.values.items()}
        values["read_center_px"] = self.read_center
        values["scan_frame"] = self.scan_frame
        values["exclude_regions_px"] = tuple(self.exclude_regions)
        return values

    def input_changed(self, key):
        if key in {"read_path", "plan_path", "target_path", "reference_path"}:
            self.ui.protect_path(self.values[key].get())
        if self.resetting_target_scale:
            return
        if key == "plan_path" and not self.values["target_path"].get().strip():
            self.resetting_target_scale = True
            self.values["target_scale"].set("100")
            self.resetting_target_scale = False
        if key in DETECTION_KEYS:
            if (key != "detection_method"
                    and DETECTION[self.values["detection_method"].get()] not in {"binary", "auto"}):
                self.values["detection_method"].set("二值区域中心（可调阈值）")
                return
            self.invalidate()
            if key == "binary_polarity":
                self.read_center = None
                self.cancel_center_pick()
                self.update_center_info()
            if self.busy and not self.detection_running:
                self.source_load_pending = True
            if self.detection_after is not None:
                self.root.after_cancel(self.detection_after)
            self.detection_after = self.root.after(150, self.refresh_detection)
            return
        if key in {"target_path", "target_scale", "export_precision"}:
            if key == "target_path":
                self.resetting_target_scale = True
                self.values["target_scale"].set("100")
                self.resetting_target_scale = False
            if not self.busy:
                self.refresh_target()
            return
        if key in {"read_path", "channel"}:
            self.scan_frame = None
            self.exclude_regions = []
            self.source_data = None
            self.log.delete("1.0", END)
            self.log_messages.clear()
            self.append_log("STM 文件 / 通道已改变，原拟合与导出结果已失效。当前数据需重新校准。")
            self.update_region_info()
            self.source_info.set("等待读取当前 STM 文件 / 通道…")
            if key == "read_path":
                self.channel_keys = {"自动：优先高度正向": "auto"}
                self.channel_selector.configure(values=list(self.channel_keys))
                self.channel_choice.set("自动：优先高度正向")
                if self.values["channel"].get() != "auto":
                    self.values["channel"].set("auto")
            for _fig, ax, canvas in self.plots.values():
                ax.clear()
                ax.set_axis_off()
                canvas.draw_idle()
        self.invalidate()
        if key in PROCESSING_KEYS:
            self.source_data = None
            self.source_info.set("处理参数已改变，等待读取与执行…")
        if key not in {"model", "match_radius", "min_matches", "inlier_tolerance", "export_precision", "target_path"}:
            self.preview_data = None
            self.cancel_center_pick()
            if key != "reference_path":
                self.read_center = None
            self.update_center_info()
        if key in {"read_path", "channel"} | PROCESSING_KEYS:
            if self.source_load_after is not None:
                self.root.after_cancel(self.source_load_after)
            self.source_load_after = self.root.after(250, lambda: self.start(False))

    def refresh_target(self):
        data = self.result or self.preview_data
        if data is None:
            self.invalidate()
            return
        try:
            target = prepare_target(self.snapshot(), data["pattern"], data["mapping"],
                                    data["plan_px"], data["colors"], data["read_image"].shape)
            updated = {**data, **target, "source_paths": {**data["source_paths"],
                       "target_path": self.values["target_path"].get().strip()}}
            if self.result is not None:
                updated["fit"] = set_export_targets(data["fit"], target["target_px"])
                updated = check_target_export(updated, self.values["export_precision"].get())
                self.result = updated
                allowed = updated["fit"]["export_allowed"]
                self.export_button.configure(state="normal" if allowed else "disabled")
                self.report_button.configure(state="normal")
                self.append_log(f"已生成新点阵补偿：目标 {len(target['target_px'])} 点，补偿 {len(updated['fit']['corrected_points'])} 点；沿用原校准模型、匹配与手选中心。")
                if not allowed:
                    self.append_log("XML 导出受阻：" + "；".join(updated["fit"]["export_blockers"]))
                adjustment = target["target_adjustment"]
                if adjustment["scale"] != 1:
                    self.append_log(f"实际目标等比缩放为 {100 * adjustment['scale']:.6g}%；保留外接框中心。原始 XML 未修改。")
            self.preview_data = updated
            self.target_load_error = None
            self.show_data(updated)
            if self.result is not None:
                self.preview_tabs.select(self.plots["计划 / 补偿点"][2].get_tk_widget().master)
            self.status.set("新点阵补偿已更新，请检查目标与补偿坐标后导出。")
        except Exception as error:
            self.target_load_error = str(error)
            self.export_button.configure(state="disabled")
            self.report_button.configure(state="disabled")
            self.status.set("下次目标未更新：" + str(error))
        finally:
            self.update_target_info()

    def auto_scale_target(self):
        if self.busy or self.result is None:
            return
        values, baseline = self.snapshot(), self.result
        try:
            original = prepare_target({**values, "target_scale": "100"}, baseline["pattern"], baseline["mapping"],
                                      baseline["plan_px"], baseline["colors"], baseline["read_image"].shape,
                                      require_in_bounds=False)
        except Exception as error:
            self.target_load_error = str(error)
            self.export_button.configure(state="disabled")
            self.report_button.configure(state="disabled")
            self.update_target_info()
            self.status.set("无法缩小：" + str(error))
            return
        self.set_busy(True)
        self.export_button.configure(state="disabled")
        self.report_button.configure(state="disabled")
        self.status.set("正在搜索可导出的等比例尺寸；保持目标中心并检查取整…")

        def calculate():
            job = {"target_scale_job": True, "baseline": baseline}
            try:
                mapping = baseline["mapping"]
                integer = values["export_precision"] == "整数（匹配现有样例）"
                job["solution"] = fit_targets_to_canvas(
                    baseline["fit"], original["original_target_px"],
                    quantize=(lambda points: mapping.to_pixels(np.round(mapping.to_native(points)))) if integer else None,
                    quantization_step_px=np.abs(mapping.pixels_per_native) if integer else None)
                self.messages.put((values, job, None))
            except Exception as error:
                self.messages.put((values, job, str(error)))
        threading.Thread(target=calculate, daemon=True).start()

    def finish_target_scale(self, values, job, error):
        if self.result is not job["baseline"] or self.snapshot() != values:
            if self.result is job["baseline"]:
                self.refresh_target()
            self.status.set("搜索期间输入已变化，已丢弃旧缩放建议；请按当前输入重新操作。")
            return
        if error:
            self.target_load_error = "自动缩小未完成：" + error
            self.export_button.configure(state="disabled")
            self.report_button.configure(state="disabled")
            self.status.set(self.target_load_error)
            return
        # Setting the percentage re-reads the original XML and repeats the final
        # export checks. Never apply a search result to a changed input silently.
        self.values["target_scale"].set(format(job["solution"]["scale_percent"], ".17g"))
        if not self.target_load_error and self.result["fit"]["export_allowed"]:
            self.status.set(f"已缩放至原目标的 {job['solution']['scale'] * 100:.6g}%；导出范围检查通过。")

    def import_target(self):
        if self.busy or self.result is None:
            self.status.set("请先用测试点阵完成拟合校准，再导入新的正式点阵。")
            return
        self.input_tabs.select(self.target_page)
        path = self.ui.filedialog.askopenfilename(parent=self.root, title="导入新的目标点阵 XML（期望读回坐标）",
                                         filetypes=[("PicoLITH XML", "*.xml")])
        if path:
            self.values["target_path"].set(path)

    def update_target_info(self):
        state = "disabled" if self.busy or self.result is None else "normal"
        for button in (self.target_file_button, self.target_import_button, self.target_scale_button, self.target_scale_reset):
            button.configure(state=state)
        self.target_scale_entry.configure(state=state)
        if self.result is None:
            self.target_info.set("请先完成测试点阵的拟合校准。")
            self.export_button.configure(text="导出 XML…")
            return
        data, fit = self.result, self.result["fit"]
        summary = f"已有校准：计划 {len(data['plan_px'])} 点，可靠匹配 {fit['inliers']} 点。\n模型 {fit['selected_model']}。\n"
        if self.target_load_error:
            self.target_info.set(summary + "新点阵尚未成功读取：" + self.target_load_error)
            return
        if data["source_paths"].get("target_path", "") != self.values["target_path"].get().strip():
            self.target_info.set(summary + "新点阵尚未成功读取；校准保留，请检查文件。")
            return
        custom = bool(data["source_paths"].get("target_path"))
        self.export_button.configure(text="导出新点阵…" if custom else "导出 XML…")
        summary += f"{'新目标' if custom else '原图案目标'}：{len(data['target_px'])} 点；补偿坐标：{len(fit['corrected_points'])} 点。\n"
        adjustment = data.get("target_adjustment", {"scale": 1.0})
        summary += f"实际目标尺寸：原图案的 {100 * adjustment['scale']:.6g}%（等比，中心不变）。\n"
        summary += "检查通过，可导出补偿 XML。" if fit["export_allowed"] else "导出受阻：" + "；".join(fit["export_blockers"])
        self.target_info.set(summary)

    def refresh_detection(self):
        self.detection_after = None
        if self.busy:
            self.detection_after = self.root.after(150, self.refresh_detection)
            return
        has_preview = self.preview_data is not None
        data = self.preview_data if has_preview else self.source_data
        if data is None:
            self.detection_info.set("尚无可用于定位的处理图，请先读取 STM 或重新预览输入。")
            self.status.set("二值定位等待当前 STM 图像读取与处理。")
            return
        if not has_preview:
            data = {key: value for key, value in data.items() if key != "cfg"}
        values = self.snapshot()
        if DETECTION[values["detection_method"]] == "auto":
            self.detection_running = True
            self.set_busy(True)
            self.status.set("正在组合多阈值与多尺度候选…")
            threading.Thread(target=self.detection_worker, args=(data, values, has_preview), daemon=True).start()
            return
        try:
            updated = attach_detection({**data, "fit": None}, values)
            self.finish_detection(updated, has_preview)
        except Exception as error:
            self.finish_detection(data, has_preview, str(error))

    def detection_worker(self, data, values, has_preview):
        try:
            updated = attach_detection({**data, "fit": None}, values)
            self.messages.put((values, {**updated, "detection_job": has_preview}, None))
        except Exception as error:
            self.messages.put((values, {**data, "detection_job": has_preview}, str(error)))

    def finish_detection(self, data, has_preview, error=None):
        if error is None:
            updated = data
            if has_preview:
                updated["cfg"] = replace(updated["cfg"], **detection_values(self.snapshot()))
                self.preview_data = updated
                self.show_data(updated)
            else:
                self.source_data = updated
                self.show_source(updated)
            self.update_detection_info(updated)
            name = "自动识别" if updated.get("auto_detection") is not None else "二值定位" if updated.get("binary_detection") is not None else "STM 读回"
            self.preview_tabs.select(self.plots[name][2].get_tk_widget().master)
            self.status.set("点定位预览已更新；请核对区域中心，再重新拟合。")
        else:
            failed = {**data, "fit": None, "binary_detection": None, "auto_detection": None, "binary_error": str(error)}
            failed.pop("detected_read", None)
            if has_preview:
                self.preview_data = failed
                self.show_data(failed)
            else:
                self.source_data = failed
                self.show_source(failed)
            name = "自动识别" if DETECTION[self.values["detection_method"].get()] == "auto" else "二值定位"
            self.preview_tabs.select(self.plots[name][2].get_tk_widget().master)
            self.detection_info.set(str(error))
            self.status.set("点定位参数未生效：" + str(error))

    def update_detection_info(self, data):
        automatic = data.get("auto_detection")
        if automatic is not None:
            self.detection_info.set(f"自动识别：{len(automatic['points'])} 个候选参与匹配；{len(automatic['review_points'])} 个弱候选仅供查看。\n青色圈：多方法支持；绿色圈：单方法稳定；橙色叉：待检查。支持次数不是概率，候选数不是成功写入数。")
            return
        detected = data.get("binary_detection")
        if detected is None:
            self.detection_info.set("二值化未启用；原亮峰法保留。")
        else:
            self.detection_info.set(f"阈值 {self.values['binary_threshold'].get()}；有效候选区域 {len(detected['points'])} 个。\n白色为阈值前景，绿色中心为面积与有效测量检查后保留的候选。候选数不代表成功写入数。")

    def select_channel(self, *_):
        key = self.channel_keys[self.channel_choice.get()]
        if key != self.values["channel"].get():
            self.values["channel"].set(key)

    def update_source_info(self, data):
        source = data["stm_source"]
        self.source_data = data
        self.channel_keys = {"自动：优先高度正向": "auto"}
        for item in source["channels"]:
            label = f"{item['channel_id']} · {item['title']}"
            self.channel_keys[label] = str(item["channel_id"])
        self.channel_selector.configure(values=list(self.channel_keys))
        chosen = self.values["channel"].get()
        self.channel_choice.set(next(label for label, key in self.channel_keys.items() if key == chosen))
        height, width = source["data"].shape
        text = (f"{source['source_format']} · {width}×{height} 采样点\n"
                f"通道 {source['channel_id']}：{source['title']} · Z 单位：{source['z_unit'] or '未提供'}")
        dx, dy = source["dx_nm"], source["dy_nm"]
        if dx is not None and dy is not None:
            text += f"\n文件标称视野：{width * dx:.6g}×{height * dy:.6g} nm（不改变画布换算）"
        else:
            text += "\n文件未提供可信的标称 XY 尺寸"
        text += f"\n{source['selection_reason']}"
        invalid = int((~np.isfinite(source["data"])).sum())
        if invalid:
            text += f"\n无效采样点：{invalid}；保留掩膜并排除邻近检测点"
        report = data.get("processing_report", {})
        text += f"\n处理：{report.get('method', 'raw')}；修复 {report.get('scar_pixel_count', 0)} 像素"
        self.source_info.set(text)

    def show_source(self, data):
        for name, (fig, ax, canvas) in self.plots.items():
            ax.clear()
            if name == "STM 读回":
                ax.imshow(normalize_img(data["analysis_image"], valid_mask=data["valid_mask"]), cmap="gray")
                ax.set_title(f"{data['stm_source']['title']} · 点识别用图像（px）")
                ax.set_xlabel("X (px)")
                ax.set_ylabel("Y (px)")
                ax.set_axis_on()
            elif name in {"原始 STM", "划痕掩膜"}:
                self.draw_processing(ax, name, data)
            elif name == "二值定位":
                self.draw_binary(ax, data)
            elif name == "自动识别":
                self.draw_auto(ax, data)
            else:
                ax.text(.5, .5, "选择 pattern XML 后预览计划点与校准流程", ha="center", va="center", transform=ax.transAxes, gid="theme-placeholder")
                ax.set_axis_off()
            fig.tight_layout()
            canvas.draw_idle()
        name = "自动识别" if data.get("auto_detection") is not None else "二值定位" if data.get("binary_detection") is not None else "STM 读回"
        self.preview_tabs.select(self.plots[name][2].get_tk_widget().master)
        self.update_detection_info(data)

    def load_stm(self):
        if self.source_load_after is not None:
            self.root.after_cancel(self.source_load_after)
            self.source_load_after = None
        if self.busy:
            self.source_load_pending = True
            return
        self.source_load_pending = False
        self.preview_data = None
        self.read_center = None
        self.cancel_center_pick()
        values = self.snapshot()
        if not values["read_path"]:
            self.source_info.set("选择 STM 文件后自动读取；无需先选择 XML。")
            return
        self.invalidate()
        self.set_busy(True)
        self.status.set("正在读取 STM 数据与通道…")
        threading.Thread(target=self.source_worker, args=(values,), daemon=True).start()

    def source_worker(self, values):
        try:
            data = prepare_calibration_image(prepare_stm_image(values), processing_values(values))
            data = attach_detection(data, values)
            data["source_only"] = True
            self.messages.put((values, data, None))
        except Exception as error:
            self.messages.put((values, {"source_only": True}, str(error)))

    def set_busy(self, busy):
        self.busy = busy
        for button in (self.run_button, self.preview_button, self.center_button, self.read_button):
            button.configure(state="disabled" if busy else "normal")
        self.update_target_info()

    def update_center_info(self):
        if self.preview_data is None:
            self.center_info.set("计划中心：加载后自动显示；读回中心：未选择" if self.read_center is None
                                 else "等待重新预览；已选读回中心保留")
            self.coverage_info.set("有效匹配覆盖率至少40%；8×8点阵至少26点。")
            return
        data = self.preview_data
        mapping = data["mapping"]
        center = mapping.to_native(data["plan_center"])
        units = "画布" if data["shared_canvas"] else "XML坐标"
        text = f"计划中心：({center[0]:.2f}, {center[1]:.2f}) {units}"
        if self.read_center is None:
            text += "\n读回中心：未选择（自动 / 二次模型需先点选）"
        else:
            picked = mapping.to_native(self.read_center)
            delta = picked - center
            text += f"\n读回中心：({picked[0]:.2f}, {picked[1]:.2f})；ΔX={delta[0]:.2f}, ΔY={delta[1]:.2f}"
        self.center_info.set(text)
        count = len(data["plan_px"])
        self.coverage_info.set(f"有效匹配覆盖率至少40%：{count}个计划点至少需{int(np.ceil(count * MIN_MATCH_FRACTION))}个可靠匹配。")

    def begin_center_pick(self):
        if self.busy:
            return
        self.picking_center = True
        self.preview_tabs.select(0)
        if self.preview_data is None:
            self.start(False)
        else:
            self.show_data({**self.preview_data, "fit": None})
            self.prompt_center_pick()

    def prompt_center_pick(self):
        if self.picking_center:
            self.plots["STM 读回"][2].get_tk_widget().configure(cursor="crosshair")
            self.plots["二值定位"][2].get_tk_widget().configure(cursor="crosshair")
            self.plots["自动识别"][2].get_tk_widget().configure(cursor="crosshair")
            self.status.set("请在右侧 STM 图内左键点击完整点阵的中心；8×8中心在中央四点之间。Esc取消。")

    def cancel_center_pick(self):
        was_picking = self.picking_center
        self.picking_center = False
        self.plots["STM 读回"][2].get_tk_widget().configure(cursor="")
        self.plots["二值定位"][2].get_tk_widget().configure(cursor="")
        self.plots["自动识别"][2].get_tk_widget().configure(cursor="")
        if was_picking:
            self.status.set("已取消中心点选。")

    def clear_center(self):
        if self.busy:
            return
        self.cancel_center_pick()
        self.read_center = None
        self.invalidate()
        self.update_center_info()
        if self.preview_data is not None:
            self.show_data({**self.preview_data, "fit": None})
        self.status.set("中心参考已清除；自动 / 二次模型需重新点选读回中心。")

    def on_center_click(self, event):
        if self.busy or not self.picking_center or self.preview_data is None:
            return
        if event.button != 1 or event.inaxes not in {self.plots[name][1] for name in ("STM 读回", "二值定位", "自动识别")}:
            return
        if event.xdata is None or event.ydata is None:
            return
        h, w = self.preview_data["read_image"].shape
        if not (0 <= event.xdata <= w - 1 and 0 <= event.ydata <= h - 1):
            return
        self.read_center = (float(event.xdata), float(event.ydata))
        self.cancel_center_pick()
        self.invalidate()
        self.update_center_info()
        self.show_data({**self.preview_data, "fit": None})
        self.status.set("中心对应已固定；绿色点仅展示平移对齐，可继续拟合混合线性 / 二次形变。")

    def invalidate(self, *_):
        self.result = None
        self.target_load_error = None
        self.export_button.configure(state="disabled")
        self.report_button.configure(state="disabled")
        self.update_target_info()
        self.update_center_info()
        if not self.busy:
            self.status.set("输入已更新；请重新预览或拟合补偿。")

    def model_changed(self, *_):
        if MODELS[self.values["model"].get()] is None:
            self.status.set("该模型为后续扩展项，当前不能运行或导出。")

    def update_region_info(self):
        frame = "整幅原图" if self.scan_frame is None else str(self.scan_frame)
        self.region_info.set(f"扫描区（原图像素端点）：{frame}；屏蔽区：{len(self.exclude_regions)}")

    def apply_region(self, kind, rectangle):
        if kind == "frame":
            self.scan_frame = tuple(int(v) for v in rectangle)
            self.exclude_regions = []
            self.read_center = None
        else:
            self.exclude_regions.append(tuple(float(v) for v in rectangle))
        self.preview_data = None
        self.source_data = None
        self.cancel_center_pick()
        self.invalidate()
        self.update_region_info()
        self.status.set("区域已更新，请重新预览。扫描区改变后须重新点选中心。")

    def reset_regions(self):
        if self.busy:
            return
        self.scan_frame = None
        self.exclude_regions = []
        self.read_center = None
        self.preview_data = None
        self.source_data = None
        self.cancel_center_pick()
        self.invalidate()
        self.update_region_info()

    def select_region(self, kind):
        if self.busy:
            return
        try:
            values = self.snapshot()
            if kind == "frame":
                values["scan_frame"] = None
            image_data = prepare_stm_image(values)
            array = image_data["read_image"]
        except Exception as error:
            self.ui.messagebox.showerror("请先选择输入", str(error), parent=self.root)
            return
        dialog = Toplevel(self.root)
        dialog.title("框定完整扫描区" if kind == "frame" else "屏蔽标尺 / 文字 / 干扰点")
        dialog.geometry("760x740")
        dialog.transient(self.root)
        ttk.Label(dialog, text=("拖动框选整个扫描视野（包含所有扫描位置），不要只框点阵。此操作重置中心和旧屏蔽区。"
                              if kind == "frame" else "拖动框选要忽略的区域。只排除候选点，不改变坐标、像素或扫描范围。"),
                  wraplength=700, padding=8).pack(fill="x")
        figure = Figure(figsize=(6, 6), dpi=100)
        axis = figure.add_subplot(111)
        axis.imshow(normalize_img(array, valid_mask=image_data["valid_mask"]), cmap="gray")
        canvas = FigureCanvasTkAgg(figure, master=dialog)
        canvas.get_tk_widget().pack(fill="both", expand=True)
        self.theme.register_figure(figure, canvas)
        selected = []

        def on_select(start, end):
            if any(value is None for value in (start.xdata, start.ydata, end.xdata, end.ydata)):
                return
            height, width = array.shape
            left, right = sorted((start.xdata, end.xdata))
            top, bottom = sorted((start.ydata, end.ydata))
            selected[:] = [max(0, int(np.floor(left))), max(0, int(np.floor(top))),
                           min(width - 1, int(np.ceil(right))), min(height - 1, int(np.ceil(bottom)))]

        selector = RectangleSelector(axis, on_select, useblit=True, button=[1],
                                     minspanx=1, minspany=1, spancoords="data", interactive=True)

        def accept():
            if len(selected) != 4 or selected[2] <= selected[0] or selected[3] <= selected[1]:
                return
            self.apply_region(kind, selected)
            selector.disconnect_events()
            dialog.destroy()
            if self.values["plan_path"].get():
                self.start(False)
            else:
                self.load_stm()

        buttons = ttk.Frame(dialog, padding=8)
        buttons.pack(fill="x")
        ttk.Button(buttons, text="应用选择", command=accept).pack(side="right")
        ttk.Button(buttons, text="取消", command=dialog.destroy).pack(side="right", padx=6)
        self.theme.refresh_widgets(dialog)
        self.ui.attach(dialog)
        self.ui.register_figure(figure, canvas)
        dialog.grab_set()
        canvas.draw_idle()

    def show_help(self):
        self.ui.messagebox.showinfo("二维校准操作流程", "1. 选择 STM 原始文件（MI / GWY / GSF）或普通图片，自动读取并预览；核对通道、方向、标称尺寸。再选择 PicoLITH XML，默认共用 512×512 画布，无需 nm 尺寸。\n"
            "2. 有边框时框定完整扫描区；标尺、文字和干扰点用屏蔽区排除。预览 XML 行列方向。\n"
            "图像处理页默认使用完整三步流程；检查原始 STM 与划痕掩膜。该处理不做 XY 形变校准；修复像素不作为点中心测量。\n"
            "点定位页可选‘二值区域中心’，用数字或滑条调整 0–100 强度阈值，并选择亮/暗斑及区域面积范围；在‘二值定位’检查绿色候选中心。\n"
            "也可选‘自动多算法融合’，组合多阈值区域与多尺度亮/暗斑；在‘自动识别’检查候选来源。橙色弱候选不参与拟合，不根据计划网格补造观测点。\n"
            "3. 点击‘点选 / 重选读回中心’，在 STM 图点击完整计划点阵的对应中心（包含缺失点）。\n"
            "4. 默认选‘自动’，点击‘拟合补偿’。自动比较仿射与正则化二次模型的留出验证。\n"
            "5. 检查点编号、匹配连线、残差、空间支持范围和模型选择理由；40% 是可信匹配门槛。\n"
            "6. 拟合完成后，点击‘② 导入新点阵并生成补偿’，选择正式点阵 XML。新点阵可为单点、规则或不规则点阵，点数可与标定点阵不同；坐标表示期望读回位置。\n"
            "7. 沿用已有模型求逆。若补偿图案越界，在‘04 新点阵’输入尺寸百分比，或点‘自动缩小至可导出范围’；这会缩小实际写入图案，保持目标中心，包含取整检查。也可对原图案使用。检查通过后导出 XML 和报告，无需重新拟合。\n"
            "8. 在 PicoLITH 预览全部点、操作参数和执行顺序，再按相同条件写入、读回做实验验证。\n"
            "9. ‘漂移测量’导入同区域连续图像，逐帧填写真实相对采集秒数；可框选参考区或逐帧点击同一非周期标记。仅测量综合相对位移，不自动叠加到原校准。\n"
            "10. ‘起点预运动’选择刚导出的正式补偿 XML，输入低 Bias、往复方向、峰峰距离和次数。先预览，再导出独立预运动或符合条件的合并文件；最后返回正式首点。\n\n"
            "内点容差只决定可靠匹配的筛选范围；增大容差不代表提高精度，实际 RMSE 与容差均写入报告。\n"
            "二值化阈值用于提取图像区域，与内点容差不同。调阈值或切换定位方法保留中心，但需重新拟合；切换亮/暗后需重选中心。周期点阵仍需人工核对整周期歧义。\n"
            "自动读取仅解析本地文件，不连接仪器或监控目录。原始数值和无效像素掩膜保留，文件标称 nm 尺寸不改变默认画布。\n"
            "较低 Bias 不保证无写入。独立预运动后需恢复正式 Bias；实际频率和蠕变改善需验证。\n"
            "预测读回是模型模拟，不是实际实验。漂移测量已支持；TPS 和动态逆补偿仍待实现/标定。", parent=self.root)

    def save_report(self):
        if self.result is None or self.busy:
            return
        try:
            self.check_current_target()
            source = Path(self.result["source_paths"]["plan_path"])
            path = self.ui.filedialog.asksaveasfilename(parent=self.root, title="保存校准模型 / 检查报告",
                initialdir=str(source.parent), initialfile=source.stem + "_calibration_report.json",
                defaultextension=".json", filetypes=[("校准报告", "*.json")])
            if not path:
                return
            self.check_output_path(path)
            Path(path).write_text(json.dumps(calibration_report(self.result), ensure_ascii=False, indent=2,
                                             allow_nan=False), encoding="utf-8")
            self.append_log(f"校准模型和检查报告已保存：{path}（不代表实验验证）")
        except Exception as error:
            self.ui.messagebox.showerror("无法保存报告", str(error), parent=self.root)

    def check_output_path(self, path):
        protected = [self.values[k].get() for k in ("read_path", "plan_path", "target_path", "reference_path") if self.values[k].get()]
        if any(os.path.normcase(os.path.realpath(path)) == os.path.normcase(os.path.realpath(p)) for p in protected):
            raise ValueError("请使用新的输出文件名，不能覆盖输入 XML 或图像")

    def check_current_target(self):
        if self.target_load_error:
            raise ValueError("下次目标尚未成功读取：" + self.target_load_error)
        if self.result["source_paths"].get("target_path", "") != self.values["target_path"].get().strip():
            raise ValueError("下次目标尚未成功读取，请修正目标 XML 后再导出或保存报告")
        requested = positive(self.values["target_scale"].get(), "目标缩放比例 (%)") / 100
        if requested != self.result.get("target_adjustment", {}).get("scale", 1.0):
            raise ValueError("当前缩放比例尚未成功应用，请先重新生成补偿")
        if self.result.get("checked_export_precision", self.values["export_precision"].get()) != self.values["export_precision"].get():
            raise ValueError("导出精度已变化，请重新生成补偿并检查取整")

    def pick(self, key):
        path = self.ui.filedialog.askopenfilename(parent=self.root, filetypes=
            [("PicoLITH XML", "*.xml")] if key in {"plan_path", "target_path"} else STM_TYPES if key == "read_path" else IMAGE_TYPES)
        if path:
            self.values[key].set(path)

    def append_log(self, text):
        self.log_messages.append(text)
        self.log.insert(END, self.ui.text(text) + "\n")
        self.log.see(END)

    def start(self, fit):
        if self.busy:
            if not fit:
                self.source_load_pending = True
            return
        if fit and self.picking_center:
            self.status.set("请先在读回图上点选中心，或按 Esc 取消点选。")
            return
        if not fit and not self.values["plan_path"].get().strip() and not self.picking_center:
            self.load_stm()
            return
        if self.source_load_after is not None:
            self.root.after_cancel(self.source_load_after)
            self.source_load_after = None
        self.source_load_pending = False
        values = self.snapshot()
        self.invalidate()
        self.set_busy(True)
        self.status.set("正在拟合补偿…" if fit else "正在读取与预览…")
        threading.Thread(target=self.worker, args=(values, fit), daemon=True).start()

    def worker(self, values, fit):
        data = None
        try:
            data = prepare_inputs(values)
            data = attach_detection(data, values)
            data["fit"] = None
            if fit:
                if "detected_read" not in data:
                    data["detected_read"] = detect_points(data["analysis_image"], data["cfg"])
                data["fit"] = calibrate_once(data["plan_px"], data["analysis_image"], data["cfg"])
                data["fit"] = set_export_targets(data["fit"], data["target_px"])
                data = check_target_export(data, values["export_precision"])
            self.messages.put((values, data, None))
        except Exception as error:
            self.messages.put((values, data, str(error)))

    def poll(self):
        try:
            values, data, error = self.messages.get_nowait()
        except queue.Empty:
            self.root.after(100, self.poll)
            return
        try:
            self.set_busy(False)
            if data and data.get("target_scale_job"):
                self.finish_target_scale(values, data, error)
                return
            if data and "detection_job" in data:
                self.detection_running = False
                has_preview = data.pop("detection_job")
                if values == self.snapshot():
                    self.finish_detection(data, has_preview, error)
                else:
                    self.status.set("识别期间输入已变化，旧候选已丢弃；等待当前参数更新。")
                return
            current = self.snapshot()
            changed = (any(values[key] != current[key] for key in {"read_path", "channel", "scan_frame"} | PROCESSING_KEYS | DETECTION_KEYS)
                       if data and data.get("source_only") else values != current)
            if changed:
                self.status.set("计算期间输入已变化，请按当前参数重新运行。")
            elif error:
                self.cancel_center_pick()
                if data is not None and not data.get("source_only"):
                    self.preview_data = data
                    self.update_center_info()
                    self.show_data(data)
                    if "detected_read" in data:
                        required = max(data["cfg"].min_matches,
                                       int(np.ceil(data["cfg"].min_match_fraction * len(data["plan_px"]))))
                        self.append_log(f"检测候选 {len(data['detected_read'])} 个；计划 {len(data['plan_px'])} 点，至少需 {required} 个可靠对应。黄色叉号表示候选，不能直接视为成功写入点。")
                        self.append_log(f"当前内点残差门槛 {data['cfg'].ransac_residual:g} px；所选中心 {data['read_center']}。请检查中心、通道和点阵行列对应。")
                self.append_log("未完成：" + error)
                self.status.set("请根据提示修改输入。")
                self.ui.messagebox.showerror("无法读取 STM" if data and data.get("source_only") else "无法完成校准", error, parent=self.root)
            elif data.get("source_only"):
                self.update_source_info(data)
                self.show_source(data)
                self.append_log(f"已读取 {data['stm_source']['source_format']}；{data['stm_source']['selection_reason']}。原始数据未重采样。")
                self.log_processing(data)
                self.status.set("STM 已读取。可切换数据通道；选择 XML 后预览输入并点选读回中心。")
            else:
                self.update_source_info(data)
                self.preview_data = data
                self.update_center_info()
                self.show_data(data)
                self.update_detection_info(data)
                self.log_processing(data)
                p = data["pattern"].points
                self.append_log(f"XML: {len(p)} 点；画布跨度 X/Y = {np.ptp(p, axis=0).tolist()}。")
                for warning in data["pattern"].warnings:
                    if not data["shared_canvas"] or "单位" not in warning:
                        self.append_log(warning)
                if data["shared_canvas"]:
                    h, w = data["read_image"].shape
                    self.append_log(f"共用 512×512 画布；STM 图像 {w}×{h} 像素，自动对应完整视野，无需 nm 尺寸。")
                else:
                    self.append_log(f"nm / 原生单位 = {data['mapping'].nm_per_native.tolist()}；nm / px = {data['mapping'].nm_per_pixel.tolist()}")
                if data["fit"] is not None:
                    result = data["fit"]
                    self.append_log(f"请求模型：{values['model']}；实际选择：{result.get('selected_model', values['model'])}；检测候选点 {result['n_read']}")
                    self.append_log(f"有效匹配覆盖率 {result['match_fraction']:.1%}（{result['inliers']}/{result['n_plan']}）；未匹配目标点 {len(result['missing_plan_indices'])}。此比例不等同实际写入成功率。")
                    if result["center_locked"]:
                        cp = data["mapping"].to_native(result["plan_center"])
                        cr = data["mapping"].to_native(result["read_center"])
                        shift = cr - cp
                        self.append_log(f"固定中心对应；中心平移 ΔX={shift[0]:.4f}, ΔY={shift[1]:.4f}（XML画布坐标）。")
                    self.append_log(f"内点容差 = {data['cfg'].ransac_residual:g} px；匹配内点拟合 RMSE = {result['rmse_px']:.4f} px（尚未二次写入验证）")
                    self.append_log(f"本次标定 {len(data['plan_px'])} 点；下次读回目标 {len(data['target_px'])} 点。")
                    self.append_log(f"A = {result['A'].tolist()}；t(px) = {result['t'].tolist()}")
                    self.append_log(result["diagnostic"])
                    validation = result.get("validation", {})
                    self.append_log("模型选择理由：" + validation.get("selection_reason", "使用指定模型"))
                    cross_validation = validation.get("cross_validation", {})
                    if cross_validation.get("available"):
                        heldout = cross_validation["heldout_rmse_px"]
                        self.append_log(f"空间留出 RMSE：仿射 {heldout['affine']:.4f} px；二次 {heldout['quadratic']:.4f} px（条件于当前匹配，非实验验证）。")
                    else:
                        self.append_log("空间留出验证不可用：" + cross_validation.get("reason", "此指定模型未参与自动比较"))
                    support = validation.get("spatial_support", {})
                    if support:
                        self.append_log(f"观测凸包占目标面积 {support['hull_area_fraction']:.1%}；四象限点数 {support['quadrant_counts']}。")
                    self.result = data
                    self.coverage_info.set(f"有效匹配：{result['inliers']}/{result['n_plan']}（{result['match_fraction']:.1%}）；最低40%。\n未匹配目标点：{len(result['missing_plan_indices'])}。")
                    allowed = result.get("export_allowed", True)
                    self.export_button.configure(state="normal" if allowed else "disabled")
                    self.report_button.configure(state="normal")
                    if allowed:
                        self.status.set("补偿已生成；检查匹配与空间支持范围后导出。预测读回仅为模拟。")
                    else:
                        self.append_log("XML 导出受阻：" + "；".join(result.get("export_blockers", [])))
                        self.status.set("结果可审查，但暂不能导出 XML；可保存报告查看原因。")
                else:
                    self.append_log("预览完成。请确认点阵位置和尺寸与 PicoLITH 中的计划一致。")
                    self.status.set("输入预览完成；可选择扭曲模型并拟合。")
                self.prompt_center_pick()
        finally:
            self.update_target_info()
            self.root.after(100, self.poll)
            if self.source_load_pending:
                self.root.after(1, lambda: self.start(False))

    def show_data(self, data):
        read, plan, result = data["read_image"], data["plan_px"], data["fit"]
        target = data.get("target_px", plan)
        plan_center = data["plan_center"]
        read_center = None if self.read_center is None else np.asarray(self.read_center)
        for name, (fig, ax, canvas) in self.plots.items():
            ax.clear()
            if name == "参考图":
                if data["reference"] is None:
                    ax.text(.5, .5, "未选择参考图（可选）", ha="center", va="center", transform=ax.transAxes, gid="theme-placeholder")
                else:
                    ax.imshow(normalize_img(data["reference"]), cmap="gray")
                ax.set_title("参考图 · 仅供视觉对照")
                ax.set_axis_off()
            else:
                ax.set_axis_on()
                if name in {"原始 STM", "划痕掩膜"}:
                    self.draw_processing(ax, name, data)
                elif name == "二值定位":
                    self.draw_binary(ax, data)
                elif name == "自动识别":
                    self.draw_auto(ax, data)
                elif name in {"匹配 / 残差", "数据支持范围", "预测读回（模拟）"}:
                    self.draw_diagnostic(ax, name, data)
                elif name == "STM 读回":
                    ax.imshow(normalize_img(data["analysis_image"], valid_mask=data.get("valid_mask")), cmap="gray")
                    for x0, y0, x1, y1 in data.get("exclude_regions_px", ()):
                        ax.add_patch(Rectangle((x0, y0), x1 - x0, y1 - y0,
                                               facecolor="#ef4444", edgecolor="#ef4444", alpha=.2))
                    ax.scatter(*target.T, s=32, facecolors="none", edgecolors="#22bfff", label="下次读回目标")
                    if result is not None:
                        ax.scatter(*result["read_points"].T, s=15, c="#ffcf4a", marker="x", label="检测候选点")
                        matched = result["read_points"][result["inlier_read_indices"]]
                        ax.scatter(*matched.T, s=34, facecolors="none", edgecolors="#41df92", label="有效匹配读回点")
                    elif read_center is not None:
                        aligned = plan + read_center - plan_center
                        ax.scatter(*aligned.T, s=32, facecolors="none", edgecolors="#41df92", label="仅平移对齐预览")
                    if result is None and "detected_read" in data:
                        ax.scatter(*data["detected_read"].T, s=18, c="#ffcf4a", marker="x", label="检测候选点（未匹配）")
                    if read_center is not None:
                        ax.scatter(*read_center, s=140, c="#ff56de", marker="+", linewidths=2, label="手选读回中心", zorder=6)
                    ax.set_title("处理后 STM 与目标点 · 坐标不变（px）")
                else:
                    if result is None:
                        ax.scatter(*plan.T, s=25, c="#2584c5", label="本次写入计划点")
                    elif not data["source_paths"].get("target_path"):
                        used = result["used_inliers"]
                        ax.scatter(*plan[used].T, s=25, c="#2584c5", label="参与标定的计划点")
                        ax.scatter(*plan[~used].T, s=25, c="#a6a6a6", marker="x", label="未匹配计划点")
                    if result is None or not data["source_paths"].get("target_path"):
                        ax.scatter(*plan_center, s=140, c="#9c27b0", marker="+", linewidths=2, label="自动计划中心", zorder=6)
                    if result is not None:
                        corrected = result["corrected_points"]
                        ax.scatter(*target.T, s=32, facecolors="none", edgecolors="#22bfff", label="下次读回目标")
                        ax.scatter(*corrected.T, s=35, facecolors="none", edgecolors="#e2683c", label="补偿写入点")
                        ax.quiver(target[:, 0], target[:, 1], corrected[:, 0] - target[:, 0], corrected[:, 1] - target[:, 1],
                                  angles="xy", scale_units="xy", scale=1, color="#e2683c", alpha=.5)
                    ax.set_title("目标 → 补偿写入坐标（px）")
                    ax.grid(alpha=.18)
                ax.set_xlim(-.5, read.shape[1] - .5)
                ax.set_ylim(read.shape[0] - .5, -.5)
                ax.set_aspect("equal")
                ax.set_xlabel("X (px)")
                ax.set_ylabel("Y (px)")
                if ax.get_legend_handles_labels()[0]:
                    ax.legend(loc="upper right", fontsize=9)
            fig.tight_layout()
            canvas.draw_idle()

        self.update_detection_info(data)

    def log_processing(self, data):
        report = data["processing_report"]
        self.append_log(f"图像处理：{report['method']}；划痕修复 {report.get('scar_pixel_count', 0)} 像素；XY 未重采样。")
        for warning in report.get("warnings", []):
            self.append_log(warning)

    def draw_processing(self, ax, name, data):
        raw = normalize_img(data["read_image"], valid_mask=data["valid_mask"])
        ax.imshow(raw, cmap="gray")
        if name == "划痕掩膜":
            report = data["processing_report"]
            overlay = np.zeros((*raw.shape, 4))
            overlay[report["scar_positive_mask"]] = [1, .3, .2, .65]
            overlay[report["scar_negative_mask"]] = [.2, .6, 1, .65]
            ax.imshow(overlay)
            ax.set_title(f"亮痕红 / 暗痕蓝 · {report.get('scar_pixel_count', 0)} 修复像素，点识别排除")
        else:
            ax.set_title("原始 STM 数值 · 仅调整显示对比度")
        ax.set_axis_on()
        ax.set_aspect("equal")
        ax.set_xlabel("X (px)")
        ax.set_ylabel("Y (px)")

    def draw_auto(self, ax, data):
        detected = data.get("auto_detection")
        if detected is None:
            ax.text(.5, .5, data.get("binary_error") or "在‘点定位’页选择‘自动多算法融合’。\n手动中心仍由你在图上点选。",
                    ha="center", va="center", transform=ax.transAxes, gid="theme-placeholder")
            ax.set_axis_off()
            return
        ax.imshow(detected["normalized"], cmap="gray", vmin=0, vmax=100)
        points = detected["points"]
        combined = np.array([len(item["methods"]) > 1 for item in detected["point_support"]], dtype=bool)
        for selected, color, label in ((combined, "#22bfff", "多方法支持"), (~combined, "#41df92", "单方法稳定")):
            if selected.any():
                ax.scatter(*points[selected].T, s=36, facecolors="none", edgecolors=color, label=label)
        if len(detected["review_points"]):
            ax.scatter(*detected["review_points"].T, s=22, c="#ffbf3f", marker="x", label="待检查（不参与匹配）")
        if self.read_center is not None:
            ax.scatter(*self.read_center, s=130, c="#ff56de", marker="+", linewidths=2, label="固定手选中心")
        ax.set_title(f"自动多阈值＋多尺度 · {len(points)} 个候选\n图像证据筛选；缺点不补齐")
        ax.set_axis_on()
        ax.set_aspect("equal")
        ax.set_xlabel("X (px)")
        ax.set_ylabel("Y (px)")
        if ax.get_legend_handles_labels()[0]:
            ax.legend(loc="upper right", fontsize=9)

    def draw_binary(self, ax, data):
        detected = data.get("binary_detection")
        if detected is None:
            text = data.get("binary_error") or "在‘点定位’页选择二值区域中心，\n输入阈值或拖动滑条预览。"
            ax.text(.5, .5, text, ha="center", va="center", transform=ax.transAxes, gid="theme-placeholder")
            ax.set_axis_off()
            return
        ax.imshow(detected["mask"], cmap="gray", vmin=0, vmax=1, interpolation="nearest")
        if len(detected["points"]):
            ax.scatter(*detected["points"].T, s=30, facecolors="none", edgecolors="#41df92", label="区域中心候选")
        if self.read_center is not None:
            ax.scatter(*self.read_center, s=130, c="#ff56de", marker="+", linewidths=2, label="固定手选中心")
        ax.set_title(f"{data['stm_source']['title']} · 阈值 {detected['report']['threshold_percent']:g}\n"
                     f"二值化前景 / {len(detected['points'])} 个有效区域中心")
        ax.set_axis_on()
        ax.set_aspect("equal")
        ax.set_xlabel("X (px)")
        ax.set_ylabel("Y (px)")
        if ax.get_legend_handles_labels()[0]:
            ax.legend(loc="upper right", fontsize=9)

    def draw_diagnostic(self, ax, name, data):
        plan, result = data["plan_px"], data["fit"]
        if result is None:
            ax.text(.5, .5, "拟合后显示诊断；预测结果不代表实际写入", ha="center", va="center", transform=ax.transAxes, gid="theme-placeholder")
            return
        plan_ids = np.asarray(result["inlier_plan_indices"], dtype=int)
        observed = result["read_points"][result["inlier_read_indices"]]
        forward = evaluate_forward(result["model_data"], plan)
        if name == "匹配 / 残差":
            ax.imshow(normalize_img(data["analysis_image"], valid_mask=data.get("valid_mask")), cmap="gray")
            predicted = forward[plan_ids]
            ax.scatter(*observed.T, s=26, facecolors="none", edgecolors="#41df92", label="实际匹配点")
            ax.scatter(*predicted.T, s=13, c="#ffbf3f", marker="+", label="拟合位置")
            ax.quiver(predicted[:, 0], predicted[:, 1], *(observed - predicted).T,
                      angles="xy", scale_units="xy", scale=1, color="#ff5c67", label="残差箭头（原尺度）")
            for identifier, original, measured in zip(plan_ids, plan[plan_ids], observed):
                ax.plot([original[0], measured[0]], [original[1], measured[1]], color="#23bcdf", alpha=.22, linewidth=.7)
                ax.annotate(str(identifier + 1), measured, xytext=(3, 3), textcoords="offset points", fontsize=7, color="#ffbf3f")
            ax.set_title("XML 点编号 / 对应连线 / 拟合残差（px）")
        elif name == "数据支持范围":
            support = plan[plan_ids]
            ax.scatter(*support.T, s=25, c="#2584c5", label="可靠观测对应的指令位置")
            commands = result["corrected_points"]
            commands = commands[np.isfinite(commands).all(axis=1)]
            outside = np.ones(len(commands), dtype=bool)
            try:
                hull = ConvexHull(support)
                ax.add_patch(Polygon(support[hull.vertices], color="#2aa879", alpha=.16, label="观测凸包（非精度保证）"))
                outside = Delaunay(support).find_simplex(commands, tol=1e-8) < 0
            except QhullError:
                pass
            ax.scatter(*commands[~outside].T, s=30, facecolors="none", edgecolors="#e2683c", label="凸包内补偿指令")
            ax.scatter(*commands[outside].T, s=35, c="#d62728", marker="x", label="凸包外补偿指令 / 外推")
            ax.set_title("指令坐标中的数据支持范围；凸包内仍需验证")
        else:
            if not np.isfinite(result["corrected_points"]).all():
                ax.text(.5, .5, "逆解失败，无法生成完整预测；请查看导出受阻原因。", ha="center", transform=ax.transAxes, gid="theme-placeholder")
                return
            predicted = evaluate_forward(result["model_data"], result["corrected_points"])
            target = result.get("target_points", plan)
            ax.scatter(*target.T, s=34, facecolors="none", edgecolors="#2584c5", label="下次读回目标")
            ax.scatter(*predicted.T, s=20, c="#e2683c", marker="+", label="模型预测读回（模拟）")
            ax.set_title("逆解前向检查 · 未经实际二次写入验证")
        ax.grid(alpha=.15)

    def export(self):
        if self.result is None or self.busy:
            return
        data = self.result
        try:
            self.check_current_target()
            if not data["fit"].get("export_allowed", True):
                raise ValueError("当前模型未通过导出检查：" + "；".join(data["fit"].get("export_blockers", [])))
            corrected = data["fit"]["corrected_points"]
            h, w = data["read_image"].shape
            if (not np.isfinite(corrected).all() or np.any(corrected < 0)
                    or np.any(corrected[:, 0] > w - 1) or np.any(corrected[:, 1] > h - 1)):
                raise ValueError("补偿点超出扫描范围，已停止导出。请在‘04 新点阵’缩小目标，或调整目标位置；坐标不会被自动裁剪。")
            source = Path(data["source_paths"].get("target_path") or data["source_paths"]["plan_path"])
            path = self.ui.filedialog.asksaveasfilename(parent=self.root, title="保存 PicoLITH 补偿文件",
                initialdir=str(source.parent), initialfile=source.stem + "_corrected.xml",
                defaultextension=".xml", filetypes=[("PicoLITH XML", "*.xml")])
            if not path:
                return
            self.check_output_path(path)
            native = data["mapping"].to_native(corrected)
            quantization_step = None
            if self.values["export_precision"].get() == "整数（匹配现有样例）":
                rounded = np.round(native)
                if len(np.unique(rounded, axis=0)) != len(rounded):
                    raise ValueError("取整使多个补偿点重合，已停止导出；请检查点间距或确认 PicoLITH 是否支持小数坐标")
                displacement = rounded - native
                if data["mapping"].nm_per_native is not None:
                    displacement = displacement * data["mapping"].nm_per_native
                quantization = np.linalg.norm(displacement, axis=1)
                native = rounded
                quantization_step = np.abs(data["mapping"].pixels_per_native)
                actual = data["mapping"].to_pixels(native)
                if np.any(actual < 0) or np.any(actual[:, 0] > w - 1) or np.any(actual[:, 1] > h - 1):
                    raise ValueError("取整后的补偿点超出扫描范围，已停止导出")
                unit = "画布单位" if data["shared_canvas"] else "nm"
                precision_note = f"整数导出最大取整位移 = {quantization.max():.4g} {unit}。"
            else:
                precision_note = "导出含小数坐标；当前尚未在 PicoLITH 中验证小数支持。"
            export_check = assess_export(data["fit"], data["mapping"].to_pixels(native), quantization_step_px=quantization_step)
            if not export_check["allowed"]:
                raise ValueError("导出坐标（含取整）未通过检查：" + "；".join(export_check["blockers"]))
            report_path = Path(path).with_suffix(".calibration.json")
            self.check_output_path(report_path)
            report = calibration_report(data, export_check, native, self.values["export_precision"].get())
            report_path.write_text(json.dumps(report, ensure_ascii=False, indent=2, allow_nan=False), encoding="utf-8")
            write_picolith(data.get("target_pattern", data["pattern"]), native, path,
                           color_indices=data.get("target_colors", data["colors"]))
            self.motion_tools.use_formal_path(path)
            self.show_data({**data, "fit": {**data["fit"], "corrected_points": data["mapping"].to_pixels(native)}})
            self.append_log(f"已导出 {len(native)} 个补偿点：{path}")
            self.append_log(precision_note)
            self.append_log(f"取整后模型前向最大误差 = {export_check['roundtrip_max_px']:.4g} px；模型与报告：{report_path}")
            self.append_log("已保留 Colors / Operation 参数；请在 PicoLITH 中检查图案、执行顺序和参数。")
            self.status.set("已导出 PicoLITH XML。实际校准效果需用相同读取条件再次写入、读回验证。")
        except Exception as error:
            self.ui.messagebox.showerror("无法导出", str(error), parent=self.root)

    def run_loop(self):
        self.root.mainloop()


def main():
    STMApp().run_loop()


if __name__ == "__main__":
    main()
