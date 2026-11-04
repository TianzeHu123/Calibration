"""Scale desired readback targets, then invert the unchanged calibration.

Scaling exported commands directly would distort a nonlinear readback pattern.
The search below therefore keeps the target bounding-box centre and point order,
and validates each new inverse, including the application's actual XML rounding.
"""
from __future__ import annotations

import numpy as np

from stm_nonlinear import assess_export, set_export_targets


def _points(points):
    points = np.asarray(points, dtype=float)
    if points.ndim != 2 or points.shape[1] != 2 or not len(points) or not np.isfinite(points).all():
        raise ValueError("目标坐标必须为非空、有限的 N×2 数组")
    if len(np.unique(points, axis=0)) != len(points):
        raise ValueError("目标中含有重复坐标，缩放不能分开重合点")
    return points


def scale_targets(points, scale):
    """Uniformly scale the original target about its bounding-box centre.

    Always pass the original, unscaled target; successive UI changes must not
    compound previous scales. This operation does not change the calibration.
    """
    points = _points(points)
    scale = float(scale)
    if not np.isfinite(scale) or not 0 < scale <= 1:
        raise ValueError("目标缩放比例须大于 0 且不超过 1（100%）")
    if scale == 1:
        return points.copy()
    center = points.min(axis=0) / 2 + points.max(axis=0) / 2
    scaled = center + scale * (points - center)
    # Very small floating-point offsets can collapse even before XML rounding.
    return _points(scaled).copy()


def fit_targets_to_canvas(result, original_targets, *, quantize=None,
                          quantization_step_px=None):
    """Find a large exportable scale without translation, refitting, or clipping.

    ``quantize`` maps pixel commands to their actual exported pixel positions;
    e.g. mapping.to_pixels(round(mapping.to_native(points))). The callback is
    needed for custom XML origins and reversed Y axes, not just an XY step.

    Feasibility need not be monotonic: integer collisions and nonlinear support
    can create gaps. A descending deterministic mesh followed by local mesh
    refinement finds a useful candidate, not a proven global maximum. Both raw
    commands and the quantized commands must pass the existing export gates.
    """
    original = _points(original_targets)
    center = original.min(axis=0) / 2 + original.max(axis=0) / 2
    domain = np.asarray(result["model_data"]["domain_px"], dtype=float)
    if domain.shape != (4,) or not np.isfinite(domain).all() or np.any(domain[2:] <= domain[:2]):
        raise ValueError("校准模型的扫描范围无效")
    lo, hi = domain[:2], domain[2:]
    quantum = None if quantization_step_px is None else np.asarray(quantization_step_px, dtype=float)
    if quantum is not None and (quantum.shape != (2,) or not np.isfinite(quantum).all()
                                or np.any(quantum < 0)):
        raise ValueError("坐标取整步长须为非负、有限的 XY 像素步长")
    if quantum is not None and np.any(quantum > 0) and quantize is None:
        raise ValueError("整数导出检查需要实际坐标取整函数")
    if np.any(center < lo) or np.any(center > hi):
        raise ValueError("目标点阵中心已在画布外；保持中心缩小无法放入窗口，请先调整目标位置")
    blockers = result.get("validation", {}).get("model_blockers", [])
    if blockers:
        raise ValueError("缩放不能解除校准模型限制：" + "；".join(blockers))
    if not result["validation"]["spatial_support"]["spread_ok"]:
        raise ValueError("可靠点空间分布不足，缩小目标不能替代有效校准")

    evaluations = 0
    first_failure = []
    last_failure = []

    def candidate(scale):
        nonlocal evaluations, first_failure, last_failure
        evaluations += 1
        # The UI stores a percentage. Validate the exact float obtained after
        # that conversion, so a one-ULP round trip cannot cross the frame edge.
        percent = float(scale * 100.)
        scale = percent / 100.
        try:
            target = scale_targets(original, scale)
        except ValueError as error:
            last_failure = [str(error)]
            if not first_failure:
                first_failure = last_failure
            return None
        if np.any(target < lo) or np.any(target > hi):
            last_failure = ["目标点超出读回画布"]
        else:
            updated = set_export_targets(result, target)
            commands = updated["corrected_points"]
            last_failure = list(updated["export_blockers"])
            # GUI export uses strict boundaries. Do not rely on the numerical
            # tolerance in assess_export to admit tiny negative coordinates.
            if not np.isfinite(commands).all() or np.any(commands < lo) or np.any(commands > hi):
                last_failure.append("补偿点超出扫描坐标范围")
            if not last_failure:
                actual = commands.copy() if quantize is None else np.asarray(quantize(commands.copy()), dtype=float)
                assessment = assess_export(updated, actual, quantization_step_px=quantum)
                last_failure = list(assessment["blockers"])
                if actual.shape == commands.shape and (np.any(actual < lo) or np.any(actual > hi)):
                    last_failure.append("取整后的补偿点超出扫描坐标范围")
                if not last_failure:
                    return dict(scale=float(scale), scale_percent=percent, target_points=target, fit=updated,
                                assessment=assessment, center=center.copy())
        if not first_failure:
            first_failure = last_failure.copy()
        return None

    full = candidate(1.0)
    if full is not None:
        return {**full, "evaluations": evaluations}
    if len(original) == 1:
        raise ValueError("单点缩放不会改变位置；当前点无法导出，请调整目标位置。" + "；".join(first_failure))

    # First restrict the search to scales that can fit the target itself. This
    # also handles files much larger than the default 512 × 512 canvas.
    offsets = original - center
    half_span = np.max(np.abs(offsets), axis=0)
    nonzero = half_span > 0
    upper = min(1.0, float(np.min(np.minimum(center-lo, hi-center)[nonzero] / half_span[nonzero])))
    if upper <= 0:
        raise ValueError("目标中心位于画布边缘，保持中心无法容纳有宽度的点阵，请先调整位置")
    # A tiny inward step avoids numerical overshoots at exactly 0 or 511.
    upper = float(np.nextafter(upper, 0.0))
    mesh = np.r_[np.linspace(upper, upper / 32, 32),
                 upper / 32 * np.geomspace(0.5, 1e-9, 30)]
    previous = 1.0 if upper == np.nextafter(1.0, 0.0) else upper
    best = None
    for scale in mesh:
        found = candidate(float(scale))
        if found is not None:
            best = found
            break
        previous = float(scale)
    if best is None:
        reasons = list(dict.fromkeys(first_failure + last_failure))
        raise ValueError("保持点阵中心不变时，未找到可导出的缩小比例；未移动中心或裁剪点。" + "；".join(reasons))

    # Probe the complete local interval at each level. Do not interpret one
    # failed midpoint as proof that every larger scale also fails.
    for _ in range(4):
        lower, higher = best["scale"], previous
        if higher - lower < 1e-7:
            break
        last = higher
        for scale in np.linspace(higher, lower, 9)[1:-1]:
            found = candidate(float(scale))
            if found is not None:
                best = found
                previous = last
                break
            last = float(scale)
        else:
            previous = last
    return {**best, "evaluations": evaluations}
