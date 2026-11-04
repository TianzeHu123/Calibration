"""Gwyddion's plane -> polynomial rows -> horizontal-scar workflow.

The installed official Gwyddion DLL performs plane fitting/levelling, scar
marking and Laplace repair. DLLs are not redistributed by this workbench.
Polynomial rows are a NumPy port of the cited Gwyddion 2.60 linematch.c logic.
Fixed official source and a clearly labelled GitHub mirror are retained in
third_party/gwyddion with full GPL license and SHA-256 provenance.
"""

from __future__ import annotations

from contextlib import contextmanager
import copy
import ctypes as C
import os
from pathlib import Path
import threading

import numpy as np

from .core import _data


_OFFICIAL = "https://svn.code.sf.net/p/gwyddion/code/tags/gwyddion-2.60/"
_MIRROR = "https://github.com/christian-sahlmann/gwyddion/blob/b0a16600d36fca015c2c3aabda489ea38db0e969/"
SOURCES = {
    "gwyddion": {
        "name": "Gwyddion",
        "authors": "David Necas, Petr Klapetek and Gwyddion contributors",
        "version": "2.60",
        "license": "GPL-2.0-or-later",
        "repository": "https://github.com/christian-sahlmann/gwyddion",
        "repository_role": "third-party historical GitHub mirror (2.46); execution uses official installed DLL",
        "commit": "b0a16600d36fca015c2c3aabda489ea38db0e969",
        "official_tag": _OFFICIAL,
        "plane": _OFFICIAL + "modules/process/level.c",
        "rows": _OFFICIAL + "modules/process/linematch.c",
        "scars": _OFFICIAL + "modules/process/scars.c",
        "scar_detection": _OFFICIAL + "libprocess/correct.c",
        "laplace": _OFFICIAL + "libprocess/correct-laplace.c",
        "github_plane": _MIRROR + "modules/process/level.c",
        "github_rows": _MIRROR + "modules/process/linematch.c",
        "github_scar_detection": _MIRROR + "libprocess/correct.c#L2307-L2436",
    }
}
METHODS = ("gwyddion_plane", "gwyddion_rows", "gwyddion_scars")
SCAR_DEFAULTS = {
    "scar_threshold_high": 0.666, "scar_threshold_low": 0.25,
    "scar_min_length": 16, "scar_max_width": 4,
}
_LOCK = threading.RLock()
_NATIVE = None


def _bind(library, name, result, *arguments):
    function = getattr(library, name)
    function.restype = result
    function.argtypes = list(arguments)
    return function


def _installation() -> Path:
    explicit = os.environ.get("GWYDDION_HOME")
    candidates = [Path(explicit)] if explicit else [Path("D:/Program Files/Gwyddion"), Path("C:/Program Files/Gwyddion")]
    for candidate in candidates:
        bin_path = candidate if candidate.name.lower() == "bin" else candidate / "bin"
        if (bin_path / "libgwyprocess2-0.dll").is_file():
            return bin_path.resolve()
    raise ValueError("未找到本机 Gwyddion 64 位处理库；请安装 Gwyddion，或用 GWYDDION_HOME 指定安装目录。原图与 pySPM 方法仍可使用。")


class _Native:
    """Small public-C-API binding; initialized on demand under _LOCK."""

    def __init__(self):
        if os.name != "nt" or not hasattr(os, "add_dll_directory"):
            raise ValueError("当前 Gwyddion 原生处理接口需要 Windows 上的 Gwyddion 64 位安装。")
        self.bin_path = _installation()
        try:
            # Keep this handle alive. Do not change the process-wide DLL path,
            # initialize GTK, open windows, or load/save Gwyddion user settings.
            self.dll_directory = os.add_dll_directory(str(self.bin_path))
            self.base = C.CDLL(str(self.bin_path / "libgwyddion2-0.dll"))
            self.process = C.CDLL(str(self.bin_path / "libgwyprocess2-0.dll"))
            self.gobject = C.CDLL(str(self.bin_path / "libgobject-2.0-0.dll"))
            _bind(self.process, "gwy_process_type_init", None)()
            self.version = _bind(self.base, "gwy_version_string", C.c_char_p)().decode("ascii")
            ptr, real = C.c_void_p, C.c_double
            self.new = _bind(self.process, "gwy_data_field_new", ptr, C.c_int, C.c_int, real, real, C.c_int)
            self.data = _bind(self.process, "gwy_data_field_get_data", C.POINTER(real), ptr)
            self.fit_plane = _bind(self.process, "gwy_data_field_fit_plane", None, ptr,
                                   C.POINTER(real), C.POINTER(real), C.POINTER(real))
            self.plane_level = _bind(self.process, "gwy_data_field_plane_level", None, ptr, real, real, real)
            self.mark_scars = _bind(self.process, "gwy_data_field_mark_scars", None,
                                    ptr, ptr, real, real, real, real, C.c_int)
            self.max_fields = _bind(self.process, "gwy_data_field_max_of_fields", None, ptr, ptr, ptr)
            self.laplace = _bind(self.process, "gwy_data_field_laplace_solve", None, ptr, ptr, C.c_int, real)
            self.unref = _bind(self.gobject, "g_object_unref", None, ptr)
        except (OSError, AttributeError) as exc:
            if hasattr(self, "dll_directory"):
                self.dll_directory.close()
            raise ValueError(f"无法加载本机 Gwyddion 处理库（{self.bin_path}）：{exc}") from exc

    def array(self, field, shape):
        return np.ctypeslib.as_array(self.data(field), shape=(int(np.prod(shape)),)).reshape(shape)

    @contextmanager
    def field(self, values):
        ny, nx = values.shape
        field = self.new(nx, ny, float(nx), float(ny), 0)
        if not field:
            raise ValueError("Gwyddion 无法为该图像分配内存。")
        try:
            self.array(field, values.shape)[:] = values
            yield field
        finally:
            self.unref(field)


def _native() -> _Native:
    global _NATIVE
    with _LOCK:
        if _NATIVE is None:
            _NATIVE = _Native()
        return _NATIVE


def _mean_plane(data: np.ndarray, native: _Native) -> tuple[np.ndarray, dict]:
    # Official Gwyddion 2.60 modules/process/level.c L161-L176 (not zero_level):
    # https://svn.code.sf.net/p/gwyddion/code/tags/gwyddion-2.60/modules/process/level.c
    # GitHub mirror, older 2.46: https://github.com/christian-sahlmann/gwyddion/blob/b0a16600d36fca015c2c3aabda489ea38db0e969/modules/process/level.c
    ny, nx = data.shape
    with native.field(data) as field:
        fitted_a, bx, by = C.c_double(), C.c_double(), C.c_double()
        native.fit_plane(field, C.byref(fitted_a), C.byref(bx), C.byref(by))
        subtraction_a = -0.5 * (bx.value * nx + by.value * ny)
        native.plane_level(field, subtraction_a, bx.value, by.value)
        result = native.array(field, data.shape).copy()
    return result, {
        "operation": "mean_plane_subtraction", "implementation": "official_gwyddion_dll",
        "functions": ["gwy_data_field_fit_plane", "gwy_data_field_plane_level"],
        "citation": SOURCES["gwyddion"]["plane"],
        "github_reference": SOURCES["gwyddion"]["github_plane"],
        "fitted_coefficients": [fitted_a.value, bx.value, by.value],
        "subtracted_coefficients": [subtraction_a, bx.value, by.value],
        "coefficient_order": ["offset", "column_slope", "row_slope"],
        "baseline_convention": "Gwyddion level: c=-0.5*(bx*nx+by*ny); no zero_level",
    }


# SPDX-License-Identifier: GPL-2.0-or-later
# Adapted from Gwyddion, Copyright (C) 2015-2021 David Necas (Yeti).
# Official 2.60 modules/process/linematch.c L445-L528, linematch_do_poly():
# https://svn.code.sf.net/p/gwyddion/code/tags/gwyddion-2.60/modules/process/linematch.c
# Historical GitHub mirror (2.46, explicitly not the runtime version):
# https://github.com/christian-sahlmann/gwyddion/blob/b0a16600d36fca015c2c3aabda489ea38db0e969/modules/process/linematch.c
# Changes: finite unmasked ndarray API; vectorized NumPy least-squares instead
# of per-row C normal equations; preserve the global input mean in the constant
# term, as upstream does. No subsequent zero-level shift or interpolation.
def _align_rows(data: np.ndarray, degree: int, scan_axis: str) -> tuple[np.ndarray, dict]:
    oriented = data if scan_axis == "rows" else data.T
    width = oriented.shape[1]
    if width <= degree:
        raise ValueError("每条扫描线的像素数必须大于多项式阶数。")
    center = 0.5 * (width - 1)
    x = np.arange(width, dtype=float) - center
    design = np.vander(x, N=degree + 1, increasing=True)
    average = float(oriented.mean())
    coefficients = np.linalg.lstsq(design, oriented.T, rcond=None)[0]
    coefficients[0] -= average
    corrected = oriented - (design @ coefficients).T
    if scan_axis == "columns":
        corrected = corrected.T
    return corrected, {
        "operation": "align_rows_polynomial", "implementation": "numpy_port_of_gwyddion_2_60",
        "citation": SOURCES["gwyddion"]["rows"],
        "github_reference": SOURCES["gwyddion"]["github_rows"],
        "row_degree": degree, "scan_axis": scan_axis, "coordinate_center_pixel": center,
        "global_input_mean": average, "preserve_global_mean": True,
        "warnings": ["逐线多项式对齐会扣除每条扫描线拟合出的背景；宽台阶或大结构可能影响拟合，请与原图比较。"],
    }


def _repair_scars(data: np.ndarray, native: _Native, parameters: dict, scan_axis: str,
                  *, bright=True, dark=True) -> tuple[np.ndarray, dict, np.ndarray]:
    # Official modules/process/scars.c L148-L193: Both means OR of positive and
    # negative masks, followed by Laplace repair. Do not use the older mirror's
    # vertical linear interpolation as a substitute for Gwyddion 2.60.
    # https://svn.code.sf.net/p/gwyddion/code/tags/gwyddion-2.60/modules/process/scars.c
    # GitHub mark-scars source: https://github.com/christian-sahlmann/gwyddion/blob/b0a16600d36fca015c2c3aabda489ea38db0e969/libprocess/correct.c#L2307-L2436
    oriented = data if scan_axis == "rows" else data.T
    blank = np.zeros(oriented.shape, dtype=float)
    arguments = [parameters[key] for key in SCAR_DEFAULTS]
    with native.field(oriented) as field, native.field(blank) as positive, native.field(blank) as negative:
        if bright:
            native.mark_scars(field, positive, *arguments, 0)
        if dark:
            native.mark_scars(field, negative, *arguments, 1)
        positive_mask = (native.array(positive, oriented.shape) > 0).copy()
        negative_mask = (native.array(negative, oriented.shape) > 0).copy()
        native.max_fields(positive, positive, negative)
        mask = (native.array(positive, oriented.shape) > 0).copy()
        if mask.any():
            native.laplace(field, positive, -1, 1.0)
        corrected = native.array(field, oriented.shape).copy()
    if scan_axis == "columns":
        corrected, mask = corrected.T.copy(), mask.T.copy()
        positive_mask, negative_mask = positive_mask.T.copy(), negative_mask.T.copy()
    count = int(mask.sum())
    step = {
        "operation": "correct_horizontal_scars", "implementation": "official_gwyddion_dll",
        "functions": ["gwy_data_field_mark_scars", "gwy_data_field_max_of_fields", "gwy_data_field_laplace_solve"],
        "citation": SOURCES["gwyddion"]["scars"],
        "github_reference": SOURCES["gwyddion"]["github_scar_detection"],
        **parameters, "polarity": "both" if bright and dark else "positive" if bright else "negative" if dark else "none", "scan_axis": scan_axis,
        "_positive_mask": positive_mask, "_negative_mask": negative_mask,
        "repair": "laplace", "grain_id": -1, "qprec": 1.0,
        "scar_pixel_count": count, "scar_fraction": float(count / data.size),
        "warnings": ["划痕掩膜内的数值由邻域的 Laplace 解替换；请检查修复掩膜，避免将真实细长结构当作划痕。"],
    }
    return corrected, step, mask


def apply_recipe(data, recipe: dict) -> tuple[np.ndarray, dict]:
    """Run the requested cumulative workflow, with no GUI/settings side effects."""
    if not isinstance(recipe, dict):
        raise ValueError("处理配方必须是 JSON 对象。")
    method = recipe.get("method")
    if method not in METHODS:
        raise ValueError(f"未知的 Gwyddion 处理方法：{method}")
    source = _data(data, allow_nan=True)
    if not np.isfinite(source).all():
        raise ValueError("Gwyddion 三步流程暂不处理含缺失像素的图像；请选择原图，或先截取全部有效的矩形区域。")
    scan_axis = recipe.get("scan_axis", "rows")
    if scan_axis not in ("rows", "columns"):
        raise ValueError("扫描线方向必须是 rows 或 columns。")
    degree = recipe.get("row_degree", 1)
    if isinstance(degree, bool) or degree not in (0, 1, 2, 3):
        raise ValueError("逐线多项式阶数必须为 0、1、2 或 3。")
    degree = int(degree)
    parameters = {}
    for key, default in SCAR_DEFAULTS.items():
        try:
            value = float(recipe.get(key, default))
        except (TypeError, ValueError, OverflowError) as exc:
            raise ValueError("划痕阈值和尺寸必须是有限正数。") from exc
        if not np.isfinite(value) or value <= 0:
            raise ValueError("划痕阈值和尺寸必须是有限正数。")
        if key in ("scar_min_length", "scar_max_width"):
            if value != int(value):
                raise ValueError("划痕长度和宽度必须为正整数像素。")
            value = int(value)
        parameters[key] = value
    if parameters["scar_threshold_high"] < parameters["scar_threshold_low"]:
        raise ValueError("划痕硬阈值必须不小于软阈值。")
    counts = {}
    for polarity in ("positive", "negative"):
        enabled = recipe.get(f"scar_{polarity}_enabled", True)
        count = recipe.get(f"scar_{polarity}_iterations", 1)
        if not isinstance(enabled, bool) or isinstance(count, bool) or not isinstance(count, int) or not 1 <= count <= 5:
            raise ValueError("划痕开关必须为布尔值，处理次数必须为 1–5 的整数。")
        counts[polarity] = count if enabled else 0
    with _LOCK:
        native = _native()
        result, step = _mean_plane(source, native)
        steps = [step]
        mask = np.zeros(source.shape, dtype=bool)
        positive_mask, negative_mask = mask.copy(), mask.copy()
        if method in ("gwyddion_rows", "gwyddion_scars"):
            result, step = _align_rows(result, degree, scan_axis)
            steps.append(step)
        if method == "gwyddion_scars":
            noise_input = result.copy()
            passes = []
            for index in range(max(counts.values())):
                result, step, current_mask = _repair_scars(result, native, parameters, scan_axis,
                    bright=index < counts["positive"], dark=index < counts["negative"])
                current_positive = step.pop("_positive_mask")
                current_negative = step.pop("_negative_mask")
                positive_mask |= current_positive
                negative_mask |= current_negative
                mask |= current_mask
                passes.append({"iteration": index + 1,
                    "positive_pixels": int(current_positive.sum()), "negative_pixels": int(current_negative.sum())})
                if not current_mask.any():
                    break
            if passes:
                step.update(requested_iterations=counts, passes=passes,
                    scar_pixel_count=int(mask.sum()), scar_fraction=float(mask.mean()),
                    polarity="both" if all(counts.values()) else "positive" if counts["positive"] else "negative")
                steps.append(step)
        else:
            noise_input = result.copy()
    if not np.isfinite(result).all():
        raise ValueError("Gwyddion 处理产生了无效数值，请保留原图并检查数据范围。")
    report = {
        "method": method, "source_id": "gwyddion", "source": copy.deepcopy(SOURCES["gwyddion"]),
        "library_version": native.version, "library_path": str(native.bin_path / "libgwyprocess2-0.dll"),
        "citations": list(dict.fromkeys(url for item in steps for url in (item["citation"], item["github_reference"]))),
        "shape_preserved": True, "xy_resampled": False, "smoothing": False,
        "scar_pixel_count": int(mask.sum()), "scar_fraction": float(mask.mean()),
        "scar_mask": mask, "scar_positive_mask": positive_mask, "scar_negative_mask": negative_mask,
        "noise_input": noise_input, "steps": steps,
        "warnings": [warning for item in steps for warning in item.get("warnings", [])],
    }
    if native.version != "2.60":
        report["warnings"].append(f"本机 Gwyddion 为 {native.version}；处理编排按已核对的 2.60 源码实现。")
    return result, report
