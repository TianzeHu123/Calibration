"""Image-only consensus locations; no planned grid or fitted map enters detection.

Threshold regions and scale-normalized LoG maxima are complementary candidates
of image features, not atom locations.  Consensus scores describe agreement,
not a probability of correct identification or successful STM writing.
"""
from __future__ import annotations

import numpy as np
from scipy import ndimage as ndi

from stm_binary import binary_detection


def _valid_pixels(image, valid_mask, exclude_regions_px):
    valid = np.isfinite(image)
    if valid_mask is not None:
        valid &= np.asarray(valid_mask, dtype=bool)
    for x0, y0, x1, y1 in exclude_regions_px:
        left, top = max(0, int(np.ceil(x0))), max(0, int(np.ceil(y0)))
        right = min(image.shape[1], int(np.floor(x1)) + 1)
        bottom = min(image.shape[0], int(np.floor(y1)) + 1)
        if left < right and top < bottom:
            valid[top:bottom, left:right] = False
    return valid


def _mad(values):
    return float(1.4826 * np.median(np.abs(values - np.median(values))))


def _local_evidence(raw, valid, point, sigma, noise):
    """Measure contrast on un-clipped analysis values, away from unsafe pixels."""
    x, y = point
    radius = max(3, int(np.ceil(3 * sigma)))
    ix, iy = int(round(x)), int(round(y))
    if (ix - radius < 0 or iy - radius < 0 or
            ix + radius >= raw.shape[1] or iy + radius >= raw.shape[0]):
        return None
    patch = raw[iy-radius:iy+radius+1, ix-radius:ix+radius+1]
    usable = valid[iy-radius:iy+radius+1, ix-radius:ix+radius+1]
    yy, xx = np.ogrid[iy-radius:iy+radius+1, ix-radius:ix+radius+1]
    rr = (xx-x)**2 + (yy-y)**2
    core = rr <= max(1., .65*sigma)**2
    ring = (rr >= (2*sigma)**2) & (rr <= (3*sigma)**2)
    if not usable.all() or not ring.any() or not core.any():
        return None
    background = float(np.median(patch[ring]))
    contrast = float(np.median(patch[core]) - background)
    local_noise = max(noise, _mad(patch[ring]))
    if contrast <= 4. * local_noise:
        return None
    return {"contrast": contrast, "contrast_to_noise": float(contrast / local_noise),
            "background": background}


def _isolated_peak(raw, valid, point, area, noise, merge_radius):
    """Reject stable region midpoints between resolved lobes using raw samples.

    A flat connected peak is allowed.  Two disconnected near-maximum lobes or
    a region center lying away from the observed peak require manual review.
    """
    x, y = point
    ix, iy = int(round(x)), int(round(y))
    feature_radius = max(2., np.sqrt(area / np.pi))
    radius = int(np.ceil(feature_radius)) + 3
    if (ix-radius < 0 or iy-radius < 0 or ix+radius >= raw.shape[1] or
            iy+radius >= raw.shape[0]):
        return False
    patch = raw[iy-radius:iy+radius+1, ix-radius:ix+radius+1]
    if not valid[iy-radius:iy+radius+1, ix-radius:ix+radius+1].all():
        return False
    smooth = ndi.gaussian_filter(patch, .8, truncate=3.)
    yy, xx = np.ogrid[iy-radius:iy+radius+1, ix-radius:ix+radius+1]
    rr = (xx-x)**2 + (yy-y)**2
    inside = rr <= feature_radius**2
    near_maximum = inside & (smooth >= np.max(smooth[inside]) - 2.*noise)
    _, count = ndi.label(near_maximum, structure=np.ones((3, 3)))
    if count != 1 or not np.any(near_maximum & (rr <= merge_radius**2)):
        return False
    peak_pixels = np.argwhere(near_maximum)
    if len(peak_pixels) >= 6:
        eigenvalues = np.linalg.eigvalsh(np.cov(peak_pixels.T))
        if eigenvalues[1] > 3. and eigenvalues[0] < .08*eigenvalues[1]:
            return False
    return True


def auto_detection(image, valid_mask=None, exclude_regions_px=(),
                   threshold_percent=70., polarity="bright", min_area=20,
                   max_area=400):
    """Combine five threshold regions and five LoG scales without grid completion.

    ``mask``/``normalized`` show the requested representative threshold.  The
    latter is display-only: all LoG filtering and contrast checks use the
    original floating-point analysis array.  An accepted location is one of
    the measured candidates (a medoid), never an average between distinct
    neighboring features.  ``point_support`` has exactly the order of ``points``.
    """
    # Reuse existing validation and feature definition for threshold regions.
    exclude_regions_px = tuple(exclude_regions_px)
    representative = binary_detection(image, valid_mask, exclude_regions_px,
                                      threshold_percent, polarity, min_area, max_area)
    arr = np.array(image, dtype=float, copy=True)
    valid = _valid_pixels(arr, valid_mask, exclude_regions_px)
    values = arr[valid]
    signed = (arr - float(np.median(values))) * (1 if polarity == "bright" else -1)
    signed[~valid] = 0.
    span = float(np.ptp(values))
    epsilon = max(span * np.finfo(float).eps * 32., np.finfo(float).tiny)
    differences = []
    for axis in (0, 1):
        pair_valid = (valid[1:, :] & valid[:-1, :] if axis == 0 else
                      valid[:, 1:] & valid[:, :-1])
        differences.append(np.diff(signed, axis=axis)[pair_valid])
    differences = np.concatenate(differences)
    noise = max(_mad(differences) / np.sqrt(2.) if differences.size else 0., epsilon)
    thresholds = sorted(set(float(np.clip(float(threshold_percent) + d, 5., 95.))
                            for d in (-30., -15., 0., 15., 30.)))
    sigma_low = max(.8, np.sqrt(min_area / (2*np.pi)) * .6)
    sigma_high = max(sigma_low, min(12., min(arr.shape)/10.,
                                   np.sqrt(max_area / (2*np.pi)) * 1.2))
    sigmas = np.unique(np.geomspace(sigma_low, sigma_high, 5))
    merge_radius = float(np.clip(np.sqrt(min_area / np.pi) * .5, 1.2, 2.))
    report = {"method": "image_only_threshold_log_consensus", "polarity": polarity,
              "analysis_source": "input_analysis_array", "uses_planned_points": False,
              "coordinate_convention": "x=column/right, y=row/down",
              "thresholds_percent": thresholds, "log_sigmas_px": sigmas.tolist(),
              "log_scale_normalization": "-sigma^2 * laplacian_of_gaussian",
              "log_filter_truncate_sigma": 3., "log_response_mad_multiplier": 4.5,
              "minimum_two_axis_curvature_ratio": .08,
              "contrast_noise_multiplier": 4., "noise_estimate": noise,
              "merge_radius_px": merge_radius, "min_area": int(min_area),
              "max_area": int(max_area), "threshold_reports": [], "log_scale_reports": [],
              "representative_threshold": representative["report"],
              "score_definition": "cross_setting_agreement_not_probability",
              "acceptance": "2 thresholds + 2 scales, or 3 scales, or 3 thresholds + isolated raw peak",
              "binary_only_peak_check": {"smoothing_sigma_px": .8,
                                         "near_maximum_noise_multiplier": 2.,
                                         "connected_peak_required": True},
              "rejected_contrast_or_boundary": 0,
              "rejected_ridge_curvature": 0,
              "regions_accepted": 0, "review_count": 0}
    candidates = []
    for threshold in thresholds:
        result = binary_detection(arr, valid_mask, exclude_regions_px,
                                  threshold, polarity, min_area, max_area)
        report["threshold_reports"].append(result["report"])
        for point, area in zip(result["points"], result["areas"]):
            sigma = max(.8, np.sqrt(float(area) / np.pi) * .7)
            evidence = _local_evidence(signed, valid, point, sigma, noise)
            if evidence is None:
                report["rejected_contrast_or_boundary"] += 1
                continue
            candidates.append({"point": point, "method": "binary", "setting": threshold,
                               "area_px2": int(area), **evidence})

    # Padding includes the unmeasured space outside the image.  LoG candidates
    # must have their entire finite convolution support on measured pixels.
    distance = ndi.distance_transform_edt(np.pad(valid, 1))[1:-1, 1:-1]
    for sigma in sigmas:
        safe = distance > int(np.ceil(3*sigma)) + 1
        response = -sigma*sigma * ndi.gaussian_laplace(signed, sigma, truncate=3.)
        response_values = response[safe]
        cutoff = max(epsilon, (float(np.median(response_values)) +
                     4.5*_mad(response_values)) if response_values.size else epsilon)
        maximum = ndi.maximum_filter(response, size=2*max(1, int(sigma))+1)
        maxima = safe & (response == maximum) & (response > cutoff)
        labels, count = ndi.label(maxima, structure=np.ones((3, 3)))
        slices = ndi.find_objects(labels)
        smooth = ndi.gaussian_filter(signed, sigma, truncate=3.)
        kept = 0
        for ident, region in enumerate(slices, 1):
            if region is None:
                continue
            local = np.where(labels[region] == ident, response[region], -np.inf)
            iy, ix = np.unravel_index(np.argmax(local), local.shape)
            y, x = iy + region[0].start, ix + region[1].start
            point = np.array([float(x), float(y)])
            evidence = _local_evidence(signed, valid, point, float(sigma), noise)
            if evidence is None:
                report["rejected_contrast_or_boundary"] += 1
                continue
            # A spot needs curvature in two directions.  A long scratch can
            # have strong LoG contrast but almost no curvature along its axis.
            hxx = smooth[y, x-1] + smooth[y, x+1] - 2*smooth[y, x]
            hyy = smooth[y-1, x] + smooth[y+1, x] - 2*smooth[y, x]
            hxy = (smooth[y+1, x+1] - smooth[y+1, x-1] -
                   smooth[y-1, x+1] + smooth[y-1, x-1]) / 4.
            curvature = np.linalg.eigvalsh([[hxx, hxy], [hxy, hyy]])
            if curvature[1] >= 0 or -curvature[1] < .08*(-curvature[0]):
                report["rejected_ridge_curvature"] += 1
                continue
            # A small, fully valid raw-intensity neighborhood refines the peak;
            # it cannot collect an entire broad component or bridge a mask.
            radius = max(1, int(np.ceil(sigma)))
            patch = signed[y-radius:y+radius+1, x-radius:x+radius+1]
            yy, xx = np.mgrid[-radius:radius+1, -radius:radius+1]
            weights = np.maximum(patch - evidence["background"], 0.)
            weights[(xx*xx + yy*yy) > sigma*sigma] = 0.
            if weights.sum() > 0:
                point += [np.sum(weights*xx)/weights.sum(), np.sum(weights*yy)/weights.sum()]
            candidates.append({"point": point, "method": "log", "setting": float(sigma),
                               "response": float(response[y, x]), **evidence})
            kept += 1
        report["log_scale_reports"].append({"sigma_px": float(sigma),
                                            "response_cutoff": cutoff,
                                            "maxima_count": int(count),
                                            "contrast_passed": kept})

    # Fixed-anchor grouping prevents a chain of candidates from joining
    # adjacent real features.  One setting can contribute only one vote.
    candidates.sort(key=lambda c: (-c["contrast_to_noise"], c["setting"]))
    groups = []
    for candidate in candidates:
        setting = (candidate["method"], candidate["setting"])
        eligible = [(np.linalg.norm(candidate["point"] - g[0]["point"]), i)
                    for i, g in enumerate(groups)
                    if setting not in {(c["method"], c["setting"]) for c in g}]
        distance_to, index = min(eligible, default=(np.inf, -1))
        if distance_to <= merge_radius:
            groups[index].append(candidate)
        else:
            groups.append([candidate])
    accepted, review = [], []
    for group in groups:
        locations = np.array([c["point"] for c in group])
        pair_dist = np.linalg.norm(locations[:, None] - locations[None, :], axis=2)
        chosen = group[int(np.argmin(np.sum(pair_dist, axis=1)))]
        point = chosen["point"].copy()
        spread = float(np.max(np.linalg.norm(locations-point, axis=1)))
        binary = sorted({c["setting"] for c in group if c["method"] == "binary"})
        log = sorted({c["setting"] for c in group if c["method"] == "log"})
        areas = [c["area_px2"] for c in group if c["method"] == "binary"]
        isolated = (len(binary) >= 3 and _isolated_peak(signed, valid, point,
                    float(np.median(areas)), noise, merge_radius))
        support = {"methods": sorted({c["method"] for c in group}),
                   "binary_thresholds_percent": binary, "log_sigmas_px": log,
                   "threshold_count": len(binary), "scale_count": len(log),
                   "support_count": len(group), "center_spread_px": spread,
                   "location_method": chosen["method"],
                   "isolated_raw_peak": bool(isolated),
                   "feature_radius_px": float(np.sqrt(np.median(areas)/np.pi))
                                         if areas else float(np.sqrt(2.)*min(log)),
                   "contrast_to_noise": chosen["contrast_to_noise"],
                   "stability_score": float(min(1., len(group)/5.) *
                                            np.exp(-spread/merge_radius))}
        enough = (len(binary) >= 2 and len(log) >= 2) or len(log) >= 3 or isolated
        if enough and spread <= merge_radius:
            accepted.append((point, support))
        else:
            support["review_reason"] = "insufficient_consensus_or_center_instability"
            review.append((point, support))

    # A coarse LoG scale may join two already resolved spots.  Keep the finer
    # observed spots and reject this coarse midpoint, not a synthetic average.
    merged = set()
    for i, (point, support) in enumerate(accepted):
        scale = min(support["log_sigmas_px"], default=support["feature_radius_px"] / np.sqrt(2.))
        finer = [q-point for j, (q, other) in enumerate(accepted) if i != j and
                 min(other["log_sigmas_px"], default=other["feature_radius_px"] / np.sqrt(2.)) < .8*scale and
                 merge_radius < np.linalg.norm(q-point) < 2.*scale]
        for j, u in enumerate(finer):
            if any(np.dot(u, v) < -.5*np.linalg.norm(u)*np.linalg.norm(v)
                   for v in finer[j+1:]):
                merged.add(i)
                support["review_reason"] = "coarse_scale_merges_resolved_neighbors"
                review.append((point, support))
                break
    accepted = [value for i, value in enumerate(accepted) if i not in merged]
    accepted.sort(key=lambda value: (value[0][1], value[0][0]))
    review.sort(key=lambda value: (value[0][1], value[0][0]))
    report.update(candidate_observations=len(candidates), consensus_groups=len(groups),
                  regions_accepted=len(accepted), review_count=len(review),
                  rejected_merged_neighbors=len(merged))
    return {"points": np.array([p for p, _ in accepted], dtype=float).reshape(-1, 2),
            "point_support": [s for _, s in accepted],
            "review_points": np.array([p for p, _ in review], dtype=float).reshape(-1, 2),
            "review_support": [s for _, s in review], "mask": representative["mask"],
            "normalized": representative["normalized"], "report": report}
