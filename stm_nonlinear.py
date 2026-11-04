"""Centered 2-D command-to-read models and conservative export checks.

Coordinates are read-image pixels, x right and y down. Quadratic coefficients
multiply normalized (u*u, u*v, v*v). Cross validation holds out spatial blocks
of the same automatically matched pairs, before model-specific inlier removal;
it is conditional on that correspondence, not an independent physical test.
"""
from __future__ import annotations

from dataclasses import replace

import numpy as np
from scipy.optimize import least_squares, linear_sum_assignment
from scipy.spatial import ConvexHull, QhullError, cKDTree, distance_matrix


def _basis(points, center, scale):
    uv = (np.asarray(points) - center) / scale
    return np.column_stack((uv[:, 0]**2, uv[:, 0]*uv[:, 1], uv[:, 1]**2))


def evaluate_forward(model_data, points):
    """Evaluate saved command-to-read model in image pixels (not XML units)."""
    points = np.asarray(points, dtype=float)
    if points.ndim != 2 or points.shape[1] != 2 or not np.isfinite(points).all():
        raise ValueError("坐标必须为有限的 N×2 数组")
    if model_data.get("schema_version") != 1 or model_data.get("direction") != "command-to-read":
        raise ValueError("模型格式或变换方向不兼容")
    cp, cr = np.asarray(model_data["cp"]), np.asarray(model_data["cr"])
    return ((points-cp) @ np.asarray(model_data["A"]).T + cr
            + _basis(points, cp, model_data["scale"]) @ np.asarray(model_data["B"]).T)


def _jacobians(model, points):
    uv = (np.asarray(points)-model["cp"])/model["scale"]
    sx, sy = model["scale"]
    B = np.asarray(model["B"])
    J = np.broadcast_to(model["A"], (len(uv), 2, 2)).copy()
    J[:, :, 0] += (2*uv[:, 0, None]*B[:, 0] + uv[:, 1, None]*B[:, 1])/sx
    J[:, :, 1] += (uv[:, 0, None]*B[:, 1] + 2*uv[:, 1, None]*B[:, 2])/sy
    return J


def _model(A, B, cp, cr, scale, shape, kind):
    return dict(schema_version=1, direction="command-to-read", model_type=kind,
                coordinate_convention="image-pixels;x-right;y-down;column-vectors",
                cp=np.asarray(cp).tolist(), cr=np.asarray(cr).tolist(),
                scale=np.asarray(scale).tolist(), A=np.asarray(A).tolist(),
                B=np.asarray(B).tolist(), domain_px=[0.0, 0.0, float(shape[1]-1), float(shape[0]-1)])


def _fit(src, dst, cp, cr, scale, shape, quadratic, noise):
    uv = (src-cp)/scale
    X = np.column_stack((uv, _basis(src, cp, scale))) if quadratic else uv
    if np.linalg.matrix_rank(X) < X.shape[1] or np.linalg.cond(X) > 1e3:
        raise ValueError("匹配点空间分布不足，模型拟合病态")
    initial = np.linalg.lstsq(X, dst-cr, rcond=None)[0]

    def residual(coef):
        C = coef.reshape(X.shape[1], 2)
        r = (X@C-(dst-cr)).ravel()
        # A weak ridge on curvature, in pixel units; never penalize A.
        return np.r_[r, 0.1*C[2:].ravel()] if quadratic else r

    fit = least_squares(residual, initial.ravel(), loss="soft_l1", f_scale=max(noise, 0.1),
                        max_nfev=250)
    if not fit.success or not np.isfinite(fit.x).all():
        raise ValueError("稳健形变拟合未收敛")
    C = fit.x.reshape(X.shape[1], 2)
    A = C[:2].T/scale
    B = C[2:].T if quadratic else np.zeros((2, 3))
    return _model(A, B, cp, cr, scale, shape, "quadratic" if quadratic else "affine")


def _assign(predicted, read, radius):
    """One-to-one assignment with a dedicated unmatched option for each plan."""
    distances = distance_matrix(predicted, read)
    costs = np.where(distances <= radius, distances, radius*100+1)
    costs = np.column_stack((costs, np.full((len(predicted), len(predicted)), radius+1e-6)))
    rows, cols = linear_sum_assignment(costs)
    valid = cols < len(read)
    return rows[valid], cols[valid]


def _spatial_support(plan, observed, cp):
    span = np.ptp(plan, axis=0)
    fractions = np.ptp(observed, axis=0)/np.maximum(span, 1e-12)
    quadrant = (observed[:, 0] >= cp[0]).astype(int)+2*(observed[:, 1] >= cp[1]).astype(int)
    counts = np.bincount(quadrant, minlength=4)
    try:
        hull, full_hull = ConvexHull(observed), ConvexHull(plan)
        area_fraction = float(hull.volume/full_hull.volume)
        vertices, equations = observed[hull.vertices].tolist(), hull.equations.tolist()
    except QhullError:
        area_fraction, vertices, equations = 0.0, [], []
    spread_ok = bool(np.all(fractions >= 0.5) and area_fraction >= 0.35 and (counts > 0).sum() >= 3)
    quadratic_ok = bool(spread_ok and len(observed) >= 18 and np.all(counts >= 2))
    spacing = float(np.median(cKDTree(plan).query(plan, k=2)[0][:, 1])) if len(plan) > 1 else 0.0
    return dict(span_fraction=fractions.tolist(), hull_area_fraction=area_fraction,
                quadrant_counts=counts.tolist(), hull_vertices_px=vertices,
                hull_equations=equations, spread_ok=spread_ok, quadratic_ok=quadratic_ok,
                extrapolation_margin_px=0.25*spacing,
                policy="XY跨度各至少50%、凸包面积至少35%、至少3象限；二次需18点且各象限至少2点。凸包外推最多计划点距的1/4。")


def _cross_validate(src, dst, cp, cr, scale, shape, noise):
    blocks = (src[:, 0] >= cp[0]).astype(int)+2*(src[:, 1] >= cp[1]).astype(int)
    errors = {"affine": [], "quadratic": []}
    folds = []
    try:
        for block in range(4):
            test = blocks == block
            if test.sum() < 2 or (~test).sum() < 12:
                raise ValueError("空间留出块或训练点不足")
            metrics = {"block": block, "training_count": int((~test).sum()), "heldout_count": int(test.sum())}
            for kind in errors:
                fitted = _fit(src[~test], dst[~test], cp, cr, scale, shape, kind == "quadratic", noise)
                error = np.linalg.norm(evaluate_forward(fitted, src[test])-dst[test], axis=1)
                errors[kind].extend(error.tolist())
                metrics[kind+"_rmse_px"] = float(np.sqrt(np.mean(error**2)))
            folds.append(metrics)
    except ValueError as error:
        return dict(available=False, reason=str(error), folds=folds, accepted=False)
    rmse = {k: float(np.sqrt(np.mean(np.square(v)))) for k, v in errors.items()}
    improvement = rmse["affine"]-rmse["quadratic"]
    # Use both a relative and an absolute floor, and demand improvement in at
    # least 3 of 4 held-out spatial blocks. These are software policy thresholds.
    threshold = max(0.1, 0.25*rmse["quadratic"])
    better_blocks = sum(f["quadratic_rmse_px"] < f["affine_rmse_px"] for f in folds)
    accepted = (improvement >= threshold and rmse["quadratic"] <= 0.8*rmse["affine"] and better_blocks >= 3)
    return dict(available=True, heldout_rmse_px=rmse, improvement_px=improvement,
                required_improvement_px=threshold, better_blocks=better_blocks,
                folds=folds, accepted=bool(accepted),
                scope="条件于同一组自动匹配；模型特有的内点筛除前进行四象限留出，非物理验证",
                policy="二次留出RMSE至少下降20%，绝对下降>=max(0.1px,二次RMSE/4)，至少3个空间块改善")


def _inverse(model, targets):
    A = np.asarray(model["A"])
    if np.linalg.det(A) <= 1e-8 or np.linalg.cond(A) > 100:
        return np.full_like(targets, np.nan), ["中心线性部分折叠或近奇异，不能可靠求逆"]
    initial = np.asarray(model["cp"])+np.linalg.solve(A, (targets-model["cr"]).T).T
    if model["model_type"] != "quadratic":
        return initial, []
    upper = np.asarray(model["domain_px"])[2:]
    commands, failures = [], []
    for i, (target, guess) in enumerate(zip(targets, initial)):
        fit = least_squares(lambda p: evaluate_forward(model, p[None])[0]-target,
                            np.clip(guess, 1e-9, upper-1e-9), bounds=(np.zeros(2), upper),
                            jac=lambda p: _jacobians(model, p[None])[0], max_nfev=100,
                            ftol=1e-11, xtol=1e-11, gtol=1e-11)
        commands.append(fit.x)
        if not fit.success or np.linalg.norm(fit.fun) > 1e-4:
            failures.append(i)
    return np.asarray(commands), (["{} 个目标无法在有效视野内可靠求逆".format(len(failures))] if failures else [])


def assess_export(result, command_points, quantization_step_px=None):
    """Check all commands, including quantized XML points mapped back to pixels.

    Return a JSON-safe assessment. Passing this check is not a proof of global
    injectivity: Jacobians are inspected on a 33x33 grid plus command positions.
    """
    commands = np.asarray(command_points, dtype=float)
    target = np.asarray(result.get("target_points", result["plan_points"]))
    model = result["model_data"]
    blockers = list(result.get("validation", {}).get("model_blockers", []))
    blockers.extend(result.get("validation", {}).get("target_inverse_blockers", []))
    info = dict(allowed=False, blockers=blockers, roundtrip_max_px=None)
    if commands.shape != target.shape or not np.isfinite(commands).all():
        blockers.append("补偿坐标数量不符或存在无效值")
        return info
    lo, hi = np.asarray(model["domain_px"][:2]), np.asarray(model["domain_px"][2:])
    outside = np.any((commands < lo-1e-8) | (commands > hi+1e-8), axis=1)
    if outside.any():
        blockers.append("{} 个补偿点超出扫描坐标范围；不能裁切到边缘".format(int(outside.sum())))
    if len(np.unique(commands, axis=0)) != len(commands):
        blockers.append("补偿/取整后出现重复坐标")
    observed = np.asarray(result["plan_points"])[result["inlier_plan_indices"]]
    support = result["validation"]["spatial_support"]
    if not support["spread_ok"]:
        blockers.append("可靠点空间分布不足，不能支持全图补偿")
    if model["model_type"] == "quadratic":
        equations = np.asarray(support["hull_equations"])
        margin = support["extrapolation_margin_px"]
        outside_hull = (np.any(commands@equations[:, :2].T+equations[:, 2] > margin+1e-6, axis=1)
                        if equations.size else np.ones(len(commands), dtype=bool))
        info["outside_support_count"] = int(outside_hull.sum())
        if outside_hull.any():
            blockers.append("{} 个二次补偿点超出可靠观测凸包及 {:.3g}px 容许边距；需要扩大标定点覆盖或改用仿射".format(int(outside_hull.sum()), margin))
    region = np.vstack((target, commands, observed))
    lower, upper = region.min(axis=0), region.max(axis=0)
    gx, gy = np.meshgrid(np.linspace(lower[0], upper[0], 33), np.linspace(lower[1], upper[1], 33))
    probes = np.vstack((np.column_stack((gx.ravel(), gy.ravel())), commands))
    jac = _jacobians(model, probes)
    determinant = np.linalg.det(jac)
    singular = np.linalg.svd(jac, compute_uv=False)
    info.update(jacobian_min_determinant=float(determinant.min()),
                jacobian_min_singular_value=float(singular[:, -1].min()),
                jacobian_sample_count=len(probes), global_injectivity_proven=False)
    if determinant.min() <= 0 or singular[:, -1].min() < 0.05 or np.max(singular[:, 0]/singular[:, -1]) > 100:
        blockers.append("检测到折叠或近奇异形变，禁止导出")
    error = np.linalg.norm(evaluate_forward(model, commands)-target, axis=1)
    quantum = np.zeros(2) if quantization_step_px is None else np.asarray(quantization_step_px, dtype=float)
    if quantum.shape != (2,) or not np.isfinite(quantum).all() or np.any(quantum < 0):
        raise ValueError("坐标取整步长须为非负、有限的 XY 像素步长")
    tolerance = 1e-4+0.51*np.linalg.norm(quantum)*float(singular[:, 0].max())
    info.update(roundtrip_max_px=float(error.max()), roundtrip_rmse_px=float(np.sqrt(np.mean(error**2))),
                quantized_roundtrip_tolerance_px=float(tolerance), quantization_step_px=quantum.tolist())
    if error.max() > tolerance:
        blockers.append("补偿坐标回代误差超过取整容差")
    info["blockers"] = list(dict.fromkeys(blockers))
    info["allowed"] = not info["blockers"]
    return info


def set_export_targets(result, target_points):
    """Invert a desired readback layout without refitting its calibration.

    Calibration point indices, spatial support and model validation always
    refer to the original plan. Only target-dependent export fields change.
    """
    target = np.asarray(target_points, dtype=float)
    if target.ndim != 2 or target.shape[1] != 2 or not len(target) or not np.isfinite(target).all():
        raise ValueError("目标坐标必须为非空、有限的 N×2 数组")
    if len(np.unique(target, axis=0)) != len(target):
        raise ValueError("目标中含有重复坐标，请为每个点使用不同位置")
    updated = dict(result)
    updated["validation"] = dict(result["validation"])
    corrected, blockers = _inverse(result["model_data"], target)
    updated["target_points"] = target.copy()
    updated["corrected_points"] = corrected
    updated["validation"]["target_inverse_blockers"] = blockers
    assessment = assess_export(updated, corrected)
    updated["validation"]["export_assessment"] = assessment
    updated.update(export_allowed=assessment["allowed"], export_blockers=assessment["blockers"])
    return updated


def linear_result_metadata(result, cfg):
    cp = result["plan_center"] if result["center_locked"] else np.zeros(2)
    cr = result["read_center"] if result["center_locked"] else result["t"]
    model = _model(result["A"], np.zeros((2, 3)), cp, cr, np.ones(2), cfg.scan_shape, cfg.distortion_type)
    support = _spatial_support(result["plan_points"], result["plan_points"][result["inlier_plan_indices"]],
                               np.mean(result["plan_points"], axis=0))
    result.update(selected_model=cfg.distortion_type, requested_model=cfg.distortion_type, model_data=model,
                  validation=dict(selection_reason="按用户选择拟合线性模型", spatial_support=support,
                                  physical_validation=False, model_blockers=[]))
    return set_export_targets(result, result["plan_points"])


def calibrate_nonlinear(plan, read, image, cfg):
    from stm_calibration import _centered_lattice_starts, _fit_pairs, gaussian_spot_image

    cp, cr = np.asarray(cfg.plan_center_px), np.asarray(cfg.read_center_px)
    scale = np.maximum(np.max(np.abs(plan-cp), axis=0), 1.0)
    spacing = float(np.median(cKDTree(plan).query(plan, k=2)[0][:, 1]))
    radius = min(max(cfg.nearest_match_maxdist, 3*cfg.ransac_residual), 0.45*spacing)
    starts = [("manual_center", np.eye(2))]
    extent = np.quantile(np.abs(read-cr), .75, axis=0)/np.maximum(np.quantile(np.abs(plan-cp), .75, axis=0), 1e-9)
    if np.isfinite(extent).all() and np.all(extent > 0):
        starts.append(("manual_center_extent", np.diag(extent)))
    minimum = max(3, cfg.min_matches, int(np.ceil(cfg.min_match_fraction*len(plan))))
    candidates, failures = [], []

    def initializations():
        yield from starts
        if not candidates:
            for label, A, _ in _centered_lattice_starts(plan, read, cfg, radius):
                yield label, A

    for label, start in initializations():
        try:
            model = _model(start, np.zeros((2, 3)), cp, cr, scale, cfg.scan_shape, "affine")
            previous = None
            for iteration in range(5):
                pi, ri = _assign(evaluate_forward(model, plan), read, radius)
                if len(pi) < max(3, cfg.min_matches):
                    raise ValueError("中心附近可识别对应点不足")
                pairs = np.column_stack((pi, ri))
                if previous is not None and np.array_equal(previous, pairs):
                    break
                if iteration == 0:
                    # RANSAC establishes the affine seed; its inlier mask must
                    # NOT remove curved edge points from subsequent candidates.
                    seed_cfg = replace(cfg, distortion_type="affine", min_matches=3,
                                       ransac_residual=max(cfg.ransac_residual, 0.6*radius))
                    A, _, _, _ = _fit_pairs(plan[pi], read[ri], seed_cfg)
                    model = _model(A, np.zeros((2, 3)), cp, cr, scale, cfg.scan_shape, "affine")
                else:
                    model = _fit(plan[pi], read[ri], cp, cr, scale, cfg.scan_shape, False, cfg.ransac_residual)
                previous = pairs
            support = _spatial_support(plan, plan[pi], cp)
            affine = _fit(plan[pi], read[ri], cp, cr, scale, cfg.scan_shape, False, cfg.ransac_residual)
            cv = (_cross_validate(plan[pi], read[ri], cp, cr, scale, cfg.scan_shape, cfg.ransac_residual)
                  if support["quadratic_ok"] else dict(available=False, accepted=False, reason="点数或空间覆盖不足以验证二次模型"))
            choose_quad = bool(support["quadratic_ok"] and (cfg.distortion_type == "quadratic" or cv["accepted"]))
            fitted = (_fit(plan[pi], read[ri], cp, cr, scale, cfg.scan_shape, True, cfg.ransac_residual)
                      if choose_quad else affine)
            residual = np.linalg.norm(evaluate_forward(fitted, plan[pi])-read[ri], axis=1)
            inliers = residual <= cfg.ransac_residual
            if inliers.sum() < minimum:
                raise ValueError("可靠匹配 {}/{}，要求至少 {} 个".format(int(inliers.sum()), len(plan), minimum))
            fitted = _fit(plan[pi[inliers]], read[ri[inliers]], cp, cr, scale, cfg.scan_shape,
                          choose_quad, cfg.ransac_residual)
            residual = np.linalg.norm(evaluate_forward(fitted, plan[pi])-read[ri], axis=1)
            inliers &= residual <= cfg.ransac_residual
            if inliers.sum() < minimum:
                raise ValueError("重新拟合后的可靠匹配不足 {} 个".format(minimum))
            candidates.append((int(inliers.sum()), float(np.sqrt(np.mean(residual[inliers]**2))),
                               fitted, pi, ri, inliers, residual, cv, label))
        except ValueError as error:
            failures.append(str(error))
    if not candidates:
        raise ValueError("校准失败：{}。识别 {}/{} 点，所选读回中心 ({:.2f}, {:.2f}) px，残差门槛 {:.2f} px。请检查中心、点识别和周期对应。".format(
            "；".join(dict.fromkeys(failures)), len(read), len(plan), cr[0], cr[1], cfg.ransac_residual))
    count, rmse, model, pi, ri, inliers, residual, cv, label = min(candidates, key=lambda item: (-item[0], item[1]))
    selected = model["model_type"]
    reason = ("二次形变通过空间留出比较" if selected == "quadratic" and cv["accepted"] else
              "手动指定二次形变，但空间留出尚未证明改善" if selected == "quadratic" else
              "采用仿射："+(cv.get("reason") or "二次模型未达到空间留出改善门槛"))
    blockers = []
    if cfg.distortion_type == "quadratic" and not cv["accepted"]:
        blockers.append("指定二次模型未通过空间留出验证，请采用自动/仿射或改善标定数据")
    support = _spatial_support(plan, plan[pi[inliers]], cp)
    if selected == "quadratic" and not support["quadratic_ok"]:
        blockers.append("二次模型最终可靠点的空间覆盖不足")
    used = np.zeros(len(plan), dtype=bool)
    used[pi[inliers]] = True
    predicted = evaluate_forward(model, plan)
    A = np.asarray(model["A"])
    result = dict(read_points=read, plan_points=plan.copy(), predicted_points=predicted,
                  A=A, t=cr-A@cp, plan_center=cp.copy(), read_center=cr.copy(), center_shift=cr-cp,
                  center_locked=True, rmse_px=rmse, median_abs_px=float(np.median(residual[inliers])),
                  inliers=count, match_fraction=count/len(plan), missing_plan_indices=np.flatnonzero(~used),
                  n_read=len(read), n_plan=len(plan), matched_plan_indices=pi, matched_read_indices=ri,
                  inlier_plan_indices=pi[inliers], inlier_read_indices=ri[inliers], used_inliers=used,
                  plan_image=gaussian_spot_image(plan, image.shape, cfg.blob_sigma), pred_read=predicted,
                  selected_model=selected, requested_model=cfg.distortion_type, model_data=model,
                  validation=dict(selection_reason=reason, initialization=label, cross_validation=cv, spatial_support=support,
                                  physical_validation=False, model_blockers=blockers,
                                  assignment_radius_px=radius, ridge_lambda=0.01),
                  diagnostic=reason+"；已锁定手动中心。残差和预测仅用于已有数据诊断，实际改善须再次写入读回；需人工检查周期错配。")
    if label == "manual_center_lattice":
        result["diagnostic"] += "点阵恢复初值采用坐标轴已对齐、仿射接近单位矩阵的先验（正行列式、条件数≤3、矩阵差范数≤0.7）。"
    return set_export_targets(result, plan)
