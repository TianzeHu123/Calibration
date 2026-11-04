"""Offline relative STM image motion, with masked NCC and explicit time units.

The displacement is that of IMAGE FEATURES, not a measured piezo displacement.
It combines reading drift, scan distortion, creep, and changes of image contrast.
Do not subtract it directly from the existing command/read calibration. The
caller must supply actual acquisition-reference times in seconds; file mtime is
not an acquisition clock. Arrays and the static calibration are never modified.
"""
from __future__ import annotations

import numpy as np
from scipy import ndimage as ndi
from scipy.signal import fftconvolve


def _finite_number(value, name, positive=False):
    try:
        number = float(value)
    except (TypeError, ValueError):
        raise ValueError(f"{name}须为有限数值") from None
    if not np.isfinite(number) or (positive and number <= 0):
        raise ValueError(f"{name}须为有限{'正' if positive else ''}数值")
    return number


def _measured(image, mask):
    array = np.asarray(image, dtype=float)
    if array.ndim != 2 or min(array.shape) < 2:
        raise ValueError("漂移图像须为宽高至少 2 的二维数组")
    valid = np.isfinite(array)
    if mask is not None:
        supplied = np.asarray(mask, dtype=bool)
        if supplied.shape != array.shape:
            raise ValueError("漂移图像与有效像素掩膜尺寸不一致")
        valid &= supplied
    return array, valid


def _crop_pair(reference, moving, rv, mv, roi):
    height, width = reference.shape
    if roi is None:
        rectangle = (0, 0, width-1, height-1)
    else:
        numbers = np.asarray(roi, dtype=float)
        if (numbers.shape != (4,) or not np.isfinite(numbers).all()
                or not np.equal(numbers, np.floor(numbers)).all()):
            raise ValueError("漂移 ROI 须为四个整数像素端点 x0,y0,x1,y1")
        rectangle = tuple(int(value) for value in numbers)
    x0, y0, x1, y1 = rectangle
    if not (0 <= x0 < x1 < width and 0 <= y0 < y1 < height):
        raise ValueError("漂移 ROI 须位于图像内，且宽高至少为 2 像素")
    region = np.s_[y0:y1+1, x0:x1+1]
    return reference[region], moving[region], rv[region], mv[region], rectangle


def _standardized(array, valid):
    # Never put nearest-neighbour fills or scar replacements into the measured
    # statistics. Standardization also keeps tiny native-current units stable.
    values = array[valid]
    if len(values) < 32:
        raise ValueError("漂移 ROI 中每帧至少需要 32 个有效测量像素")
    center = float(values.mean())
    scale = float(np.sqrt(np.mean((values-center)**2)))
    if not np.isfinite(scale) or scale <= 0:
        raise ValueError("漂移 ROI 缺乏强度变化，不能确定平移")
    normalized = np.zeros(array.shape, dtype=float)
    normalized[valid] = (values-center)/scale
    return normalized


def _masked_ncc(reference, moving, rv, mv):
    """Linear (not circular) correlation, normalized on each valid overlap."""
    r, m = _standardized(reference, rv), _standardized(moving, mv)
    vr, vm = rv.astype(float), mv.astype(float)

    def correlate(first, second):
        return fftconvolve(first, second[::-1, ::-1], mode="full")

    count = np.rint(np.maximum(correlate(vr, vm), 0))
    safe_count = np.maximum(count, 1)
    r_sum, m_sum = correlate(r, vm), correlate(vr, m)
    r_var = np.maximum(correlate(r*r, vm) - r_sum*r_sum/safe_count, 0)
    m_var = np.maximum(correlate(vr, m*m) - m_sum*m_sum/safe_count, 0)
    covariance = correlate(r, m) - r_sum*m_sum/safe_count
    denominator = np.sqrt(r_var*m_var)
    # Half of the smaller valid measurement set must overlap. Tiny overlaps can
    # otherwise give a misleading perfect correlation at a distant position.
    enough = count >= max(32, .5*min(int(rv.sum()), int(mv.sum())))
    valid = enough & (denominator > 1e-8*safe_count)
    score = np.full(count.shape, -np.inf)
    score[valid] = np.clip(covariance[valid]/denominator[valid], -1, 1)
    return score, count, valid


def _refine_peak(score, row, col, allowed):
    """Fit a local 2-D quadratic only when it has a well-defined maximum."""
    patch = score[row-1:row+2, col-1:col+2]
    if patch.shape != (3, 3) or not np.isfinite(patch).all() or not allowed[row-1:row+2, col-1:col+2].all():
        return np.zeros(2), False
    dy, dx = np.mgrid[-1:2, -1:2]
    design = np.column_stack((np.ones(9), dy.ravel(), dx.ravel(),
                              dy.ravel()**2, (dy*dx).ravel(), dx.ravel()**2))
    coef = np.linalg.lstsq(design, patch.ravel(), rcond=None)[0]
    hessian = np.array([[2*coef[3], coef[4]], [coef[4], 2*coef[5]]])
    if np.max(np.linalg.eigvalsh(hessian)) >= -1e-8 or np.linalg.cond(hessian) > 1e6:
        return np.zeros(2), False
    offset = -np.linalg.solve(hessian, coef[1:3])
    if not np.isfinite(offset).all() or np.max(np.abs(offset)) > .75:
        return np.zeros(2), False
    return offset, True


def measure_translation(reference, moving, reference_valid=None, moving_valid=None,
                        roi_px=None, max_shift_px=20., prior_shift_xy=None,
                        prior_radius_px=2.):
    """Measure moving-image feature displacement relative to reference.

    move_image_to_reference_shift_yx is the shift to apply to MOVING for
    alignment. observed_shift_xy = -shift_yx[::-1]: a feature moving right has
    positive observed X. A prior is supplied in this observed (x,y) convention.
    Scores are explainable NCC quality indicators, not confidence probabilities.
    Repeated strong peaks are rejected unless an explicit prior resolves them.
    """
    maximum = _finite_number(max_shift_px, "最大位移", positive=True)
    r, rv = _measured(reference, reference_valid)
    m, mv = _measured(moving, moving_valid)
    if r.shape != m.shape:
        raise ValueError("漂移帧须具有相同采样尺寸；不会自动缩放图像")
    r, m, rv, mv, rectangle = _crop_pair(r, m, rv, mv, roi_px)
    prior = None
    if prior_shift_xy is not None:
        prior = np.asarray(prior_shift_xy, dtype=float)
        if prior.shape != (2,) or not np.isfinite(prior).all():
            raise ValueError("位移先验须为有限的 X,Y 像素位移")
        radius = _finite_number(prior_radius_px, "先验半径", positive=True)

    score, count, valid = _masked_ncc(r, m, rv, mv)
    row, col = np.indices(score.shape)
    dy, dx = row-(r.shape[0]-1), col-(r.shape[1]-1)
    within_max = dx*dx+dy*dy <= maximum*maximum
    allowed = valid & within_max
    if prior is not None:
        allowed &= (dx+prior[0])**2+(dy+prior[1])**2 <= radius*radius
    if not allowed.any():
        raise ValueError("最大位移 / 先验 / 有效重叠约束内没有可测的图像对应")
    candidate = np.where(allowed, score, -np.inf)
    peak_row, peak_col = np.unravel_index(np.argmax(candidate), candidate.shape)
    best = float(score[peak_row, peak_col])
    offset, subpixel = _refine_peak(score, peak_row, peak_col, allowed)
    shift = np.array([dy[peak_row, peak_col], dx[peak_row, peak_col]], dtype=float)+offset
    observed = -shift[::-1]

    # Search the full region with adequate measured overlap, even when an alias
    # lies beyond max_shift. A displacement bound alone is not proof that a
    # periodic grid has an identifiable absolute shift.
    maxima = valid & (score == ndi.maximum_filter(score, size=5, mode="constant", cval=-np.inf))
    candidates_yx = np.argwhere(maxima & (score >= max(.6, best-.03)))
    distances = np.linalg.norm(candidates_yx-[peak_row, peak_col], axis=1)
    others = candidates_yx[distances > 3]
    repeated = bool(len(others))
    alternatives = sorted(others.tolist(), key=lambda p: score[p[0], p[1]], reverse=True)
    alternatives_in_prior = any(allowed[p[0], p[1]] for p in alternatives)
    prior_resolved = bool(repeated and prior is not None and not alternatives_in_prior)
    near_boundary = not allowed[max(0, peak_row-1):peak_row+2, max(0, peak_col-1):peak_col+2].all()
    blockers = []
    if best < .6:
        blockers.append("归一化相关低于软件质量门槛 0.60，图像可能变化或缺乏可辨识特征")
    if repeated and not prior_resolved:
        blockers.append("存在相近强度的重复 / 周期相关峰，不能唯一确定位移；请选择非周期标记 ROI 或提供可信先验")
    if near_boundary:
        blockers.append("相关峰接触最大位移或先验边界；请扩大约束并重新核对")
    if np.max(score[valid]) > best+.03:
        blockers.append("约束之外存在更强相关峰，当前位移候选不能可靠接受")
    alternative_report = [dict(observed_shift_xy=[float(-dx[p[0], p[1]]), float(-dy[p[0], p[1]])],
                               ncc=float(score[p[0], p[1]])) for p in alternatives[:8]]
    return dict(accepted=not blockers, blockers=blockers,
        move_image_to_reference_shift_yx=shift.tolist(), observed_shift_xy=observed.tolist(),
        quality=dict(ncc=best, overlap_pixels=int(count[peak_row, peak_col]),
                     overlap_fraction=float(count[peak_row, peak_col]/min(rv.sum(), mv.sum())),
                     subpixel_refined=subpixel, at_constraint_boundary=near_boundary,
                     repeated_or_periodic_peaks=repeated, ambiguity_resolved_by_prior=prior_resolved,
                     competing_peak_count=len(others), competing_peaks=alternative_report,
                     quality_is_probability=False,
                     policy="NCC>=0.60; valid overlap>=50%; competing peak within 0.03 NCC; prior-conditioned acceptance is an assumption"),
        roi_px=list(rectangle), max_shift_px=maximum,
        prior_shift_xy=None if prior is None else prior.tolist(),
        prior_radius_px=None if prior is None else radius)


def estimate_drift(images, times_s, valid_masks=None, roi_px=None, max_shift_px=20.,
                   protocol_ids=None, shift_priors_xy=None, prior_radius_px=2.):
    """Measure 2+ equal-size frames; estimate observed image velocity in px/s.

    Times are the same acquisition-reference event for every frame, increasing
    in actual seconds. Frame-average motion does not resolve intra-scan drift.
    With 3+ frames, leave-one-moving-frame-out validation retains frame 0 as
    the fixed registration reference; this is not independent hardware proof.
    """
    images = list(images)
    times = np.asarray(times_s, dtype=float)
    if len(images) < 2 or times.shape != (len(images),) or not np.isfinite(times).all() or not np.all(np.diff(times) > 0):
        raise ValueError("漂移诊断至少需要 2 帧及一一对应、严格递增的真实秒数")
    masks = [None]*len(images) if valid_masks is None else list(valid_masks)
    priors = [None]*(len(images)-1) if shift_priors_xy is None else list(shift_priors_xy)
    if len(masks) != len(images) or len(priors) != len(images)-1:
        raise ValueError("掩膜须每帧一个；相对位移先验须每个后续帧一个")
    if protocol_ids is not None:
        protocols = list(protocol_ids)
        if len(protocols) != len(images) or any(item != protocols[0] for item in protocols):
            raise ValueError("漂移帧须使用相同读取通道、方向、采样与处理协议")
    pairs, shifts = [], [[0., 0.]]
    for i in range(1, len(images)):
        pair = measure_translation(images[0], images[i], masks[0], masks[i], roi_px,
                                   max_shift_px, priors[i-1], prior_radius_px)
        dt = float(times[i]-times[0])
        pair.update(reference_frame=0, moving_frame=i, elapsed_s=dt,
                    average_observed_velocity_px_s=(np.asarray(pair["observed_shift_xy"])/dt).tolist())
        pairs.append(pair)
        shifts.append(pair["observed_shift_xy"])
    accepted = all(pair["accepted"] for pair in pairs)
    blockers = [f"帧 {pair['moving_frame']} 相对参考帧：{reason}"
                for pair in pairs for reason in pair["blockers"]]
    trend = dict(model="two_frame_average" if len(images) == 2 else "constant_velocity_reference_anchored",
                 cross_validation_available=False, constant_velocity_supported=None)
    velocity = None
    if accepted:
        elapsed, displacement = times[1:]-times[0], np.asarray(shifts[1:])
        velocity_array = elapsed@displacement/(elapsed@elapsed)
        velocity = velocity_array.tolist()
        residual = displacement-elapsed[:, None]*velocity_array
        trend["fit_rmse_px"] = float(np.sqrt(np.mean(np.sum(residual*residual, axis=1))))
        if len(images) >= 3:
            folds = []
            for i in range(len(elapsed)):
                train = np.arange(len(elapsed)) != i
                fitted = elapsed[train]@displacement[train]/(elapsed[train]@elapsed[train])
                error = float(np.linalg.norm(displacement[i]-elapsed[i]*fitted))
                folds.append(dict(heldout_frame=i+1, prediction_error_px=error,
                                  fitted_velocity_px_s=fitted.tolist()))
            cv_rmse = float(np.sqrt(np.mean([fold["prediction_error_px"]**2 for fold in folds])))
            trend.update(cross_validation_available=True, folds=folds, heldout_rmse_px=cv_rmse,
                         constant_velocity_supported=cv_rmse <= .5,
                         validation_tolerance_px=.5,
                         validation_scope="leave one moving frame out; shared registration reference retained; not physical validation")
    warnings = ["结果为图像特征综合相对运动，不等于独立测得的压电位移；不会自动修改静态补偿。",
                "时间须为同一采集参考事件的真实秒数；文件修改时间不能替代采集时间。",
                "整帧平移模型未解决逐扫描行漂移、写入漂移或未记录的运动历史。"]
    if protocol_ids is None:
        warnings.append("调用方未提供读取协议标识，需另行核对同通道、扫描方向、采样与处理条件。")
    if trend["constant_velocity_supported"] is False:
        warnings.append("留帧预测误差超过 0.5px 软件检查门槛，不支持直接外推恒定速度。")
    return dict(schema_version=1, accepted=accepted, blockers=blockers,
        measurement="relative_image_feature_motion",
        coordinate_convention="x-right,y-down; observed_shift_xy=-move_image_to_reference_shift_yx[::-1]",
        position_unit="px", time_unit="s", times_s=times.tolist(),
        observed_shifts_xy=shifts, pairs=pairs, velocity_px_s=velocity, trend=trend,
        protocol_verified=protocol_ids is not None,
        protocol_verification_scope=("caller-supplied protocol identifiers match; acquisition conditions not independently verified"
            if protocol_ids is not None else "no protocol identifiers supplied; caller must check acquisition conditions"),
        warnings=warnings,
        static_compensation_modified=False, physical_write_read_validated=False)
