"""STM floating-point processing and a globally affine lattice calibration.

Physical coordinates are x-right/y-up; array rows increase downwards. Reciprocal
vectors use cycles/nm, never radians/nm. FFT peaks are candidates for human
indexing: brightness does not establish that a peak is a primitive reflection.
"""

from __future__ import annotations

import copy
from typing import Any

import numpy as np
from scipy import ndimage


SCHEMA_VERSION = 1
COORDINATE_CONVENTION = "x-right_y-up;column-vectors;measured-to-corrected;cycles/nm"
MAX_PIXELS = 16_777_216


def _data(value: Any, allow_nan: bool = False) -> np.ndarray:
    result = np.asarray(value, dtype=np.float64)
    if result.ndim != 2 or min(result.shape) < 2:
        raise ValueError("STM 数据必须是至少 2×2 的二维数值数组。")
    if result.size > MAX_PIXELS:
        raise ValueError("图像超过本版本 16,777,216 像素的内存限制。")
    if np.isinf(result).any() or (not allow_nan and not np.isfinite(result).all()):
        raise ValueError("输入含 NaN/Inf 或无效边界；请先选择完全有效的矩形区域。")
    if not np.isfinite(result).any():
        raise ValueError("输入没有任何有效的测量像素。")
    return result


def _positive(value: Any, name: str) -> float:
    try:
        number = float(value)
    except (TypeError, ValueError, OverflowError) as exc:
        raise ValueError(f"{name} 必须是有限正数。") from exc
    if not np.isfinite(number) or number <= 0:
        raise ValueError(f"{name} 必须是有限正数。")
    return number


def preprocess(data: Any, level: bool = True, sigma_px: float = 0.0) -> np.ndarray:
    """Copy the data; optionally subtract its least-squares plane and smooth.

    Gaussian width is explicitly in input pixels, with reflecting boundaries.
    Display contrast is deliberately absent from this numerical operation.
    NaN masks are preserved; smoothing normalizes by finite-neighbor weights.
    """
    source = _data(data, allow_nan=True)
    sigma = float(sigma_px)
    if not np.isfinite(sigma) or not 0 <= sigma <= 32:
        raise ValueError("高斯平滑宽度必须为 0–32 px。")
    result = source.copy()
    valid = np.isfinite(result)
    if level:
        ny, nx = result.shape
        xx = np.linspace(-1.0, 1.0, nx)
        yy = np.linspace(-1.0, 1.0, ny)
        if valid.all():
            mean = result.mean()
            slope_x = np.dot(result.mean(axis=0), xx) / np.dot(xx, xx)
            slope_y = np.dot(result.mean(axis=1), yy) / np.dot(yy, yy)
        else:
            # Accumulate the three-parameter normal equations without building
            # an N-pixels by 3 design matrix for large masked fields.
            columns, rows = valid.sum(axis=0), valid.sum(axis=1)
            count = int(columns.sum())
            if count < 3:
                raise ValueError("有效像素不足，至少需要三个不共线位置拟合背景平面。")
            sx, sy = np.dot(columns, xx), np.dot(rows, yy)
            sxy = np.dot(yy, valid @ xx)
            normal = np.array([[count, sx, sy],
                               [sx, np.dot(columns, xx * xx), sxy],
                               [sy, sxy, np.dot(rows, yy * yy)]])
            if np.linalg.matrix_rank(normal) < 3:
                raise ValueError("有效像素位置共线，不能确定二维背景平面。")
            finite_values = np.where(valid, result, 0.0)
            target = np.array([finite_values.sum(),
                               np.dot(finite_values.sum(axis=0), xx),
                               np.dot(finite_values.sum(axis=1), yy)])
            mean, slope_x, slope_y = np.linalg.solve(normal, target)
        result -= mean + slope_x * xx[None, :] + slope_y * yy[:, None]
    if sigma:
        if valid.all():
            result = ndimage.gaussian_filter(result, sigma=sigma, mode="reflect")
        else:
            numerator = ndimage.gaussian_filter(np.where(valid, result, 0.0), sigma=sigma, mode="reflect")
            weight = ndimage.gaussian_filter(valid.astype(float), sigma=sigma, mode="reflect")
            result[valid] = numerator[valid] / weight[valid]
    return result


def _refine_peak(power: np.ndarray, row: int, col: int) -> tuple[float, float]:
    """Fit a paraboloid to a local log-power maximum; retain safe fits only."""
    patch = power[row - 1:row + 2, col - 1:col + 2]
    yy, xx = np.mgrid[-1:2, -1:2]
    design = np.column_stack((np.ones(9), xx.ravel(), yy.ravel(),
                              xx.ravel() ** 2, xx.ravel() * yy.ravel(), yy.ravel() ** 2))
    floor = max(float(power.max()) * 1e-15, np.finfo(float).tiny)
    fit = np.linalg.lstsq(design, np.log(np.maximum(patch, floor)).ravel(), rcond=None)[0]
    hessian = np.array([[2 * fit[3], fit[4]], [fit[4], 2 * fit[5]]])
    if np.linalg.eigvalsh(hessian).max() >= -1e-12:
        return float(row), float(col)
    offset = -np.linalg.solve(hessian, fit[1:3])
    if not np.isfinite(offset).all() or np.max(np.abs(offset)) > 0.8:
        return float(row), float(col)
    return float(row + offset[1]), float(col + offset[0])


def compute_fft(data: Any, dx_nm: float, dy_nm: float, level: bool = True) -> dict:
    """Return a Hann-windowed power spectrum and unconfirmed peak candidates.

    qx runs left-to-right; qy runs top-to-bottom and is descending. The returned
    power is normalized by the squared window sum, while log_power is log10 of
    relative power (floor -12). Each candidate has a subpixel row/col and qx/qy.
    """
    source = _data(data)
    if min(source.shape) < 16:
        raise ValueError("FFT 晶格分析要求每个方向至少 16 个像素。")
    dx = _positive(dx_nm, "X 像素间距 (nm)")
    dy = _positive(dy_nm, "Y 像素间距 (nm)")
    prepared = preprocess(source, level=level)
    prepared -= prepared.mean()
    roundoff = np.finfo(float).eps * max(float(np.max(np.abs(source))), np.finfo(float).tiny) * 32
    if np.max(np.abs(prepared)) <= roundoff:
        raise ValueError("去背景后没有高于浮点误差的高度变化。")
    ny, nx = prepared.shape
    window = np.hanning(ny)[:, None] * np.hanning(nx)[None, :]
    spectrum = np.fft.fftshift(np.fft.fft2(prepared * window))
    power = np.abs(spectrum / window.sum()) ** 2
    maximum = float(power.max())
    if not np.isfinite(maximum) or maximum <= np.finfo(float).tiny:
        raise ValueError("数据没有可分析的高度变化。")
    qx = np.fft.fftshift(np.fft.fftfreq(nx, d=dx))
    qy = -np.fft.fftshift(np.fft.fftfreq(ny, d=dy))
    rows, cols = np.indices(source.shape)
    distance2 = (rows - ny // 2) ** 2 + (cols - nx // 2) ** 2
    local = power == ndimage.maximum_filter(power, size=5, mode="constant")
    candidates = local & (power > maximum * 1e-5) & (distance2 >= 9)
    candidates[:2] = candidates[-2:] = False
    candidates[:, :2] = candidates[:, -2:] = False
    positions = np.argwhere(candidates)
    order = sorted(positions, key=lambda point: power[tuple(point)], reverse=True)[:36]
    peaks = []
    for row, col in order:
        refined_row, refined_col = _refine_peak(power, int(row), int(col))
        peaks.append({
            "qx": float(qx[0] + refined_col * (qx[1] - qx[0])),
            "qy": float(qy[0] + refined_row * (qy[1] - qy[0])),
            "row": refined_row, "col": refined_col,
            "strength": float(power[row, col] / maximum),
        })
    return {
        "power": power,
        "log_power": np.log10(np.maximum(power / maximum, 1e-12)),
        "qx": qx, "qy": qy, "peaks": peaks,
        "frequency_unit": "cycles/nm",
        "processing": {"level": bool(level), "subtract_mean": True, "window": "hann"},
        "peak_status": "candidates_require_user_indexing",
    }


def _lattice_parameters(basis: np.ndarray) -> dict:
    lengths = np.linalg.norm(basis, axis=0)
    cosine = np.dot(basis[:, 0], basis[:, 1]) / np.prod(lengths)
    return {
        "a_nm": float(lengths[0]), "b_nm": float(lengths[1]),
        "gamma_deg": float(np.degrees(np.arccos(np.clip(cosine, -1, 1)))),
        "basis_columns_nm": basis.tolist(),
    }


def measure_lattice(q_vectors: Any) -> dict:
    """Direct basis from two indexed reciprocal columns, in cycles/nm (no 2pi).

    A power spectrum establishes translations, not an origin or atomic motif.
    Primitivity requires independent peak indexing and real-space validation.
    """
    q = np.asarray(q_vectors, dtype=float)
    if q.shape != (2, 2) or not np.isfinite(q).all():
        raise ValueError("请选择两条有限的二维倒易基矢。")
    norms = np.linalg.norm(q, axis=1)
    if norms.min() <= 0:
        raise ValueError("零频中心不能作为晶胞基矢。")
    if abs(np.linalg.det(q)) / np.prod(norms) < .1 or np.linalg.cond(q) > 20:
        raise ValueError("两条峰矢量接近共线或尺度差异过大，请重新选峰。")
    basis = np.linalg.inv(q)
    result = _lattice_parameters(basis)
    result.update(area_nm2=float(abs(np.linalg.det(basis))),
                  directions_deg=np.degrees(np.arctan2(basis[1], basis[0])).tolist(),
                  q_vectors_cycles_per_nm=q.tolist(),
                  primitive_status="requires_indexing_and_real_space_check",
                  coordinate_system="input_scan_xy_x_right_y_up")
    return result


def validate_calibration(calibration: Any) -> dict:
    """Validate an imported matrix independently of any unit-cell parameters."""
    if not isinstance(calibration, dict):
        raise ValueError("校准文件必须是 JSON 对象。")
    if calibration.get("schema_version") != SCHEMA_VERSION:
        raise ValueError("不支持此校准文件版本；需要 schema_version=1。")
    if calibration.get("coordinate_convention") != COORDINATE_CONVENTION:
        raise ValueError("校准矩阵的方向/坐标/频率约定与本软件不一致。")
    try:
        matrix = np.asarray(calibration.get("matrix"), dtype=float)
    except (TypeError, ValueError) as exc:
        raise ValueError("校准矩阵必须为有限的 2×2 数组。") from exc
    if matrix.shape != (2, 2) or not np.isfinite(matrix).all():
        raise ValueError("校准矩阵必须为有限的 2×2 数组。")
    singular = np.linalg.svd(matrix, compute_uv=False)
    if np.linalg.det(matrix) <= 0:
        raise ValueError("校准矩阵必须可逆且不得翻转图像手性。")
    if singular.min() < 0.05 or singular.max() > 20 or singular.max() / singular.min() > 20:
        raise ValueError("校准尺度或条件数超出本版本允许范围；请核对峰索引和单位。")
    result = copy.deepcopy(calibration)
    result["matrix"] = matrix.tolist()
    return result


def solve_calibration(q_vectors: Any, a_nm: float, b_nm: float, gamma_deg: float) -> dict:
    """Solve the unique SPD convention C = sqrt(B Gref B.T).

    q_vectors contains TWO ROWS: q1=(qx,qy), q2=(qx,qy). These must be
    independently indexed primitive reciprocal vectors for the specified cell.
    Their direct basis is A=B**(-T), not the individual reciprocal magnitudes.
    """
    q = np.asarray(q_vectors, dtype=float)
    if q.shape != (2, 2) or not np.isfinite(q).all():
        raise ValueError("请选择两条有限的二维倒易基矢 q1、q2。")
    norms = np.linalg.norm(q, axis=1)
    if norms.min() <= 0:
        raise ValueError("不能使用直流峰作为晶格基矢。")
    sine = abs(np.linalg.det(q)) / np.prod(norms)
    if sine < 0.1 or np.linalg.cond(q) > 20:
        raise ValueError("两条倒易基矢接近共线或尺度相差过大，无法可靠求解。")
    a = _positive(a_nm, "a (nm)")
    b = _positive(b_nm, "b (nm)")
    angle = float(gamma_deg)
    if not np.isfinite(angle) or not 5 <= angle <= 175:
        raise ValueError("晶胞夹角应为 5°–175°；近退化晶胞不适用于本版本。")
    gamma = np.deg2rad(angle)
    metric = np.array([[a * a, a * b * np.cos(gamma)],
                       [a * b * np.cos(gamma), b * b]])
    reciprocal = q.T
    measured = np.linalg.inv(reciprocal).T
    square = reciprocal @ metric @ reciprocal.T
    eigenvalues, eigenvectors = np.linalg.eigh(square)
    if eigenvalues.min() <= 0 or not np.isfinite(eigenvalues).all():
        raise ValueError("参考晶格和实测峰不能形成正定校准。")
    matrix = (eigenvectors * np.sqrt(eigenvalues)) @ eigenvectors.T
    calibrated = matrix @ measured
    scales = np.linalg.eigvalsh(matrix)
    warning = []
    if scales.min() < 0.75 or scales.max() > 1.25:
        warning.append("校准尺度偏离 1 超过 25%，请复核单位、基峰阶次和对应关系。")
    result = {
        "schema_version": SCHEMA_VERSION,
        "coordinate_convention": COORDINATE_CONVENTION,
        "matrix": matrix.tolist(),
        "method": "symmetric_positive_definite_metric_square_root",
        "reference_lattice": {"a_nm": a, "b_nm": b, "gamma_deg": angle},
        "measured_lattice": _lattice_parameters(measured),
        "corrected_lattice": _lattice_parameters(calibrated),
        "q_vectors_cycles_per_nm": q.tolist(),
        "diagnostic": {
            "condition_number": float(np.linalg.cond(matrix)),
            "principal_scale_factors": scales.tolist(),
            "reciprocal_separation_sine": float(sine),
            "metric_relative_residual": float(np.linalg.norm(calibrated.T @ calibrated - metric)
                                               / np.linalg.norm(metric)),
            "warnings": warning,
            "validation_note": "目标晶胞残差为代数自检，不代表独立校准准确度。",
            "scope": "全局线性畸变；无法区分真实应变与扫描畸变，无法修复非线性漂移。",
        },
    }
    return validate_calibration(result)


def apply_calibration(data: Any, dx_nm: float, dy_nm: float, calibration: dict) -> dict:
    """Inverse-map onto an axis-aligned grid, preserving floating-point heights.

    The original image center is the physical origin. x0/y0 are the physical
    coordinates of the output's TOP LEFT pixel center. Output rows go down.
    Invalid padding is NaN plus an explicit boolean valid mask; it is never
    filled with artificial zero heights. Output pitch retains the input pitch.
    For masked input, every contributing bilinear neighbor must be valid.
    """
    source = _data(data, allow_nan=True)
    dx = _positive(dx_nm, "X 像素间距 (nm)")
    dy = _positive(dy_nm, "Y 像素间距 (nm)")
    metadata = validate_calibration(calibration)
    matrix = np.asarray(metadata["matrix"], dtype=float)
    ny, nx = source.shape
    half_x, half_y = (nx - 1) * dx / 2, (ny - 1) * dy / 2
    corners = np.array([[-half_x, half_x, half_x, -half_x],
                        [-half_y, -half_y, half_y, half_y]])
    mapped = matrix @ corners
    x0, y0 = float(mapped[0].min()), float(mapped[1].max())
    width = int(np.ceil(np.ptp(mapped[0]) / dx - 1e-10)) + 1
    height = int(np.ceil(np.ptp(mapped[1]) / dy - 1e-10)) + 1
    if width < 2 or height < 2 or width * height > MAX_PIXELS:
        raise ValueError("校正输出超出尺寸限制；请核对矩阵或减小输入图像。")
    output = np.full((height, width), np.nan, dtype=float)
    mask = np.zeros((height, width), dtype=bool)
    inverse = np.linalg.inv(matrix)
    input_valid = np.isfinite(source)
    all_valid = bool(input_valid.all())
    interpolation_source = source if all_valid else np.where(input_valid, source, 0.0)
    interpolation_mask = None if all_valid else input_valid.astype(float)
    # Work by row blocks to avoid several full-image coordinate allocations.
    x = x0 + np.arange(width) * dx
    for begin in range(0, height, 256):
        end = min(begin + 256, height)
        y = y0 - np.arange(begin, end) * dy
        input_x = inverse[0, 0] * x[None, :] + inverse[0, 1] * y[:, None]
        input_y = inverse[1, 0] * x[None, :] + inverse[1, 1] * y[:, None]
        col = input_x / dx + (nx - 1) / 2
        row = (ny - 1) / 2 - input_y / dy
        valid = (col >= -1e-8) & (col <= nx - 1 + 1e-8) & (row >= -1e-8) & (row <= ny - 1 + 1e-8)
        coordinates = [np.clip(row, 0, ny - 1), np.clip(col, 0, nx - 1)]
        values = ndimage.map_coordinates(interpolation_source, coordinates,
                                         order=1, mode="nearest", prefilter=False)
        if not all_valid:
            valid_weight = ndimage.map_coordinates(interpolation_mask, coordinates,
                                                  order=1, mode="nearest", prefilter=False)
            valid &= valid_weight >= 1 - 1e-10
        output[begin:end] = np.where(valid, values, np.nan)
        mask[begin:end] = valid
    return {"data": output, "mask": mask, "dx_nm": dx, "dy_nm": dy,
            "x0_nm": x0, "y0_nm": y0,
            "resampling": "bilinear_inverse_mapping;input_pixel_pitch;center_origin",
            "calibration": metadata}


def make_demo() -> dict:
    """A synthetic, rotated triangular lattice with known SPD XY distortion."""
    ny, nx = 256, 288
    dx, dy = 0.014, 0.017
    lattice = {"a_nm": 0.246, "b_nm": 0.246, "gamma_deg": 60.0}
    gamma = np.deg2rad(lattice["gamma_deg"])
    basis = np.array([[lattice["a_nm"], lattice["b_nm"] * np.cos(gamma)],
                      [0, lattice["b_nm"] * np.sin(gamma)]])
    angle = np.deg2rad(27.0)
    rotation = np.array([[np.cos(angle), -np.sin(angle)], [np.sin(angle), np.cos(angle)]])
    basis = rotation @ basis
    true_matrix = np.array([[1.12, 0.07], [0.07, 0.91]])
    measured_q = true_matrix.T @ np.linalg.inv(basis).T
    yy, xx = np.meshgrid(((ny - 1) / 2 - np.arange(ny)) * dy,
                         (np.arange(nx) - (nx - 1) / 2) * dx, indexing="ij")
    phases = [2 * np.pi * (measured_q[0, i] * xx + measured_q[1, i] * yy) for i in range(2)]
    rng = np.random.default_rng(20260916)
    data = (np.cos(phases[0]) + 0.86 * np.cos(phases[1])
            + 0.65 * np.cos(phases[0] + phases[1]) + 0.11 * rng.normal(size=(ny, nx))
            + 0.19 * xx - 0.11 * yy)
    return {
        "data": data, "dx_nm": dx, "dy_nm": dy,
        "true_matrix": true_matrix.tolist(), "reference_lattice": lattice,
        "expected_q_vectors": measured_q.T.tolist(),
        "height_unit": "a.u.", "title": "合成 STM：旋转三角晶格 + 已知 XY 畸变",
        "description": "仅用于软件数值验证；不是实测 STM，也不代表仪器校准精度。",
    }
