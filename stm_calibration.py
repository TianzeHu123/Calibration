"""Small-distortion STM point calibration in image pixels (x=column, y=row).

The fitted forward map is read_xy = plan_xy @ A.T + t. Its inverse gives
corrected commands, under the assumption that the same read/write map persists.
Fit residuals do not measure the result of a subsequent physical write.
Periodic patterns need an identifiable anchor to resolve whole-period offsets.
"""
from __future__ import annotations

import os
import warnings
from dataclasses import dataclass
from typing import Any, Dict, Tuple

import numpy as np
from PIL import Image
from scipy import ndimage as ndi
from scipy.spatial import cKDTree
from skimage.feature import peak_local_max
from skimage.measure import ransac
from skimage.registration import phase_cross_correlation
from skimage.transform import AffineTransform, SimilarityTransform

from stm_nonlinear import _assign, assess_export, evaluate_forward, linear_result_metadata


@dataclass
class CalibConfig:
    scan_shape: Tuple[int, int] = (512, 512)
    pixel_size_nm: float = 1.0  # Compatibility only: all calculations here use px.
    distortion_type: str = "affine"
    lowpass_sigma: float = 1.2
    blob_sigma: float = 1.2
    peak_min_distance: int = 4
    peak_thresh_quantile: float = 0.985
    ransac_residual: float = 1.8
    ransac_trials: int = 3000
    nearest_match_maxdist: float = 4.5
    min_matches: int = 12
    min_match_fraction: float = 0.0
    plan_center_px: Tuple[float, float] | None = None
    read_center_px: Tuple[float, float] | None = None
    exclude_regions_px: Tuple[Tuple[float, float, float, float], ...] = ()
    valid_mask: np.ndarray | None = None
    detection_method: str = "peaks"
    binary_threshold: float = 70.0
    binary_polarity: str = "bright"
    binary_min_area: int = 20
    binary_max_area: int = 400


def _gray_array(array: np.ndarray) -> np.ndarray:
    arr = np.asarray(array, dtype=np.float64)
    if arr.ndim == 3 and arr.shape[-1] in (3, 4):
        arr = arr[..., :3] @ np.array([0.2126, 0.7152, 0.0722])
    if arr.ndim != 2 or min(arr.shape) < 2:
        raise ValueError("图像必须是二维灰度图或 RGB/RGBA 彩色图，且宽高至少为 2 像素")
    if not np.isfinite(arr).all():
        raise ValueError("图像包含 NaN 或无穷大，请先处理无效像素")
    return arr


def _load_legacy_image(path: str) -> np.ndarray:
    """Load JPEG/PNG/TIFF etc. without reducing 16-bit grayscale to 8-bit.

    RGB uses luminance weights, not the first channel. Multi-frame images are
    rejected explicitly. NPY and the first stored array of NPZ remain supported.
    RGB(A) values are interpreted as image intensity; alpha is not height data.
    """
    ext = os.path.splitext(path)[1].lower()
    if ext == ".npy":
        return _gray_array(np.load(path, allow_pickle=False))
    if ext == ".npz":
        with np.load(path, allow_pickle=False) as archive:
            if not archive.files:
                raise ValueError("NPZ 文件中没有数组")
            return _gray_array(archive[archive.files[0]])
    with Image.open(path) as image:
        if getattr(image, "n_frames", 1) != 1:
            raise ValueError("多页/多帧图像暂不支持，请将需要的帧单独导出为 TIFF 或 PNG")
        if image.mode in ("P", "CMYK", "YCbCr", "HSV", "LA", "PA"):
            image = image.convert("RGB")
        return _gray_array(np.asarray(image))


def load_any_image(path: str, channel="auto") -> np.ndarray:
    """Read native MI/GWY/GSF or retain legacy raster/NumPy semantics.

    Native arrays may contain invalid NaN pixels. Use read_stm_source and its
    valid mask when passing those measurements into display or calibration.
    """
    from stm_image_io import is_native_stm_path, read_stm_source
    if is_native_stm_path(path) or (os.path.splitext(path)[1].lower() == ".npz" and str(channel) != "auto"):
        return read_stm_source(path, channel)["data"]
    return _load_legacy_image(path)


def _analysis_array(image: np.ndarray, valid_mask: np.ndarray | None) -> tuple[np.ndarray, np.ndarray]:
    if valid_mask is None:
        arr = _gray_array(image)
        return arr, np.ones(arr.shape, dtype=bool)
    from stm_image_io import prepare_analysis_image
    return prepare_analysis_image({"data": image, "valid_mask": valid_mask})


def normalize_img(img: np.ndarray, valid_mask: np.ndarray | None = None) -> np.ndarray:
    arr, valid = _analysis_array(img, valid_mask)
    values = arr[valid]
    lo, hi = np.percentile(values, (2, 98))
    # Sparse dot images may put both percentiles at the same background level.
    if hi - lo < 0.01 * (values.max() - values.min()) or hi <= lo:
        lo, hi = float(values.min()), float(values.max())
    if hi <= lo:
        return np.zeros_like(arr)
    display = np.clip((arr - lo) / (hi - lo), 0.0, 1.0)
    display[~valid] = 0.0
    return display


def gaussian_spot_image(points_xy: np.ndarray, shape: Tuple[int, int], sigma: float = 1.2) -> np.ndarray:
    """Render a subpixel dot template; indexing stays [row=y, column=x]."""
    h, w = shape
    image = np.zeros((h, w), dtype=np.float64)
    for x, y in np.asarray(points_xy, dtype=np.float64):
        ix, iy = int(np.floor(x)), int(np.floor(y))
        dx, dy = x - ix, y - iy
        for xx, yy, weight in ((ix, iy, (1-dx)*(1-dy)),
                               (ix+1, iy, dx*(1-dy)),
                               (ix, iy+1, (1-dx)*dy),
                               (ix+1, iy+1, dx*dy)):
            if 0 <= xx < w and 0 <= yy < h:
                image[yy, xx] += weight
    return normalize_img(ndi.gaussian_filter(image, sigma=sigma))


def detect_points(image: np.ndarray, cfg: CalibConfig) -> np.ndarray:
    """Locate observed image features; never fill missing planned grid points."""
    if cfg.detection_method == "auto":
        from stm_auto_detection import auto_detection
        return auto_detection(image, cfg.valid_mask, cfg.exclude_regions_px,
                              cfg.binary_threshold, cfg.binary_polarity,
                              cfg.binary_min_area, cfg.binary_max_area)["points"]
    if cfg.detection_method == "binary":
        from stm_binary import binary_detection
        return binary_detection(image, cfg.valid_mask, cfg.exclude_regions_px,
                                cfg.binary_threshold, cfg.binary_polarity,
                                cfg.binary_min_area, cfg.binary_max_area)["points"]
    if cfg.detection_method != "peaks":
        raise ValueError("未知的点定位方法：{}".format(cfg.detection_method))
    intensity, measured = _analysis_array(image, cfg.valid_mask)
    valid = measured.copy()
    for x0, y0, x1, y1 in cfg.exclude_regions_px:
        left, top = max(0, int(np.ceil(x0))), max(0, int(np.ceil(y0)))
        right, bottom = min(intensity.shape[1], int(np.floor(x1))+1), min(intensity.shape[0], int(np.floor(y1))+1)
        if left < right and top < bottom:
            valid[top:bottom, left:right] = False
    if not valid.any():
        raise ValueError("排除区域覆盖了整张图像，请保留需要识别的扫描区域")
    if not valid.all():
        # Fill only the detection working copy from the nearest valid pixel;
        # excluded bright labels must not dominate convolution or thresholds.
        nearest = ndi.distance_transform_edt(~valid, return_distances=False, return_indices=True)
        intensity = intensity.copy()
        intensity[~valid] = intensity[tuple(nearest[:, ~valid])]
    span = float(intensity[valid].max() - intensity[valid].min())
    if span <= 0:
        return np.empty((0, 2), dtype=np.float64)
    # Percentile clipping is useful for display but biases subpixel dot centers.
    intensity = (intensity - intensity[valid].min()) / span
    contrast = intensity - ndi.gaussian_filter(intensity, sigma=max(cfg.lowpass_sigma, 3*cfg.blob_sigma))
    response = -ndi.gaussian_laplace(contrast, sigma=cfg.blob_sigma)
    response[~valid] = 0
    if response[valid].max() <= 0:
        return np.empty((0, 2), dtype=np.float64)
    threshold = max(0.05*float(response[valid].max()), float(np.quantile(response[valid], cfg.peak_thresh_quantile)))
    coords_yx = peak_local_max(response, min_distance=cfg.peak_min_distance,
                               threshold_abs=threshold, exclude_border=True)
    points = []
    radius = max(2, int(np.ceil(2.5 * cfg.blob_sigma)))
    for y, x in coords_yx:
        y1, y2 = max(0, y-radius), min(intensity.shape[0], y+radius+1)
        x1, x2 = max(0, x-radius), min(intensity.shape[1], x+radius+1)
        # A centroid touching missing instrument pixels is not a measurement.
        # Reject it rather than interpreting the convolution fill as height.
        if not measured[y1:y2, x1:x2].all():
            continue
        patch = intensity[y1:y2, x1:x2]
        weights = np.maximum(patch - patch.min(), 0.0)
        weights[~valid[y1:y2, x1:x2]] = 0
        total = float(weights.sum())
        if total <= 0:
            continue
        yy, xx = np.mgrid[y1:y2, x1:x2]
        points.append((float((xx*weights).sum()/total), float((yy*weights).sum()/total)))
    points = np.asarray(points, dtype=np.float64).reshape(-1, 2)
    for region in cfg.exclude_regions_px:
        x0, y0, x1, y1 = region
        points = points[~((points[:, 0] >= x0) & (points[:, 0] <= x1)
                          & (points[:, 1] >= y0) & (points[:, 1] <= y1))]
    return points


def build_manual_lattice_nm(
    pitch_nm: Tuple[float, float],
    size_nm: Tuple[float, float],
    angle_deg: float = 0.0,
    phase_nm: Tuple[float, float] = (0.0, 0.0),
) -> np.ndarray:
    pitch = np.asarray(pitch_nm, dtype=np.float64)
    size = np.asarray(size_nm, dtype=np.float64)
    phase = np.asarray(phase_nm, dtype=np.float64)
    if pitch.shape != (2,) or size.shape != (2,) or phase.shape != (2,):
        raise ValueError("点距、尺寸、偏移均须分别填写 X 和 Y 两个数值")
    if not np.isfinite(np.r_[pitch, size, phase, angle_deg]).all():
        raise ValueError("点阵参数必须为有限数值")
    if (pitch <= 0).any() or (size <= 0).any():
        raise ValueError("点距和计划尺寸必须大于 0 nm")
    nx, ny = np.floor(size / pitch).astype(int) + 1
    if int(nx) * int(ny) > 1_000_000:
        raise ValueError("点阵超过 100 万点，请增大点距或减小尺寸")
    xx, yy = np.meshgrid(np.arange(nx)*pitch[0], np.arange(ny)*pitch[1])
    points = np.column_stack((xx.ravel(), yy.ravel()))
    angle = np.deg2rad(angle_deg)
    rotation = np.array([[np.cos(angle), -np.sin(angle)], [np.sin(angle), np.cos(angle)]])
    return points @ rotation.T + phase


class _TranslationModel:
    def __init__(self):
        self.params = np.eye(3)

    def estimate(self, src: np.ndarray, dst: np.ndarray) -> bool:
        self.params[:2, 2] = np.mean(dst - src, axis=0)
        return True

    def residuals(self, src: np.ndarray, dst: np.ndarray) -> np.ndarray:
        return np.linalg.norm(src + self.params[:2, 2] - dst, axis=1)


class _AxisScaleModel:
    def __init__(self):
        self.params = np.eye(3)

    def estimate(self, src: np.ndarray, dst: np.ndarray) -> bool:
        source_center, target_center = src.mean(axis=0), dst.mean(axis=0)
        centered = src - source_center
        denominator = np.sum(centered**2, axis=0)
        if np.any(denominator <= 1e-12):
            return False
        scales = np.sum(centered * (dst-target_center), axis=0) / denominator
        self.params[:2, :2] = np.diag(scales)
        self.params[:2, 2] = target_center - scales*source_center
        return np.isfinite(self.params).all()

    def residuals(self, src: np.ndarray, dst: np.ndarray) -> np.ndarray:
        return np.linalg.norm(src @ self.params[:2, :2].T + self.params[:2, 2] - dst, axis=1)


class _CenteredLinearModel:
    """Estimate only A from points already relative to the chosen centers."""
    def __init__(self, model_type: str):
        self.model_type = model_type
        self.params = np.eye(3)

    def estimate(self, src: np.ndarray, dst: np.ndarray) -> bool:
        if not _check_geometry(src, self.model_type, centered=True):
            return False
        if self.model_type == "axis_scale":
            scales = np.sum(src*dst, axis=0) / np.sum(src**2, axis=0)
            self.params[:2, :2] = np.diag(scales)
        elif self.model_type == "similarity":
            denominator = float(np.sum(src**2))
            a = float(np.sum(src*dst)) / denominator
            b = float(np.sum(src[:, 0]*dst[:, 1] - src[:, 1]*dst[:, 0])) / denominator
            self.params[:2, :2] = [[a, -b], [b, a]]
        elif self.model_type == "affine":
            self.params[:2, :2] = np.linalg.lstsq(src, dst, rcond=None)[0].T
        return np.isfinite(self.params).all()

    def residuals(self, src: np.ndarray, dst: np.ndarray) -> np.ndarray:
        return np.linalg.norm(src @ self.params[:2, :2].T - dst, axis=1)


_MODELS = {"translation": (_TranslationModel, 1),
           "axis_scale": (_AxisScaleModel, 2),
           "similarity": (SimilarityTransform, 2),
           "affine": (AffineTransform, 3)}


def _check_geometry(points: np.ndarray, model_type: str, centered: bool = False) -> bool:
    if model_type == "translation":
        return len(points) >= 1
    if not len(points):
        return False
    relative = points if centered else points - points.mean(axis=0)
    if model_type == "axis_scale":
        return bool(np.all(np.sum(relative**2, axis=0) > 1e-12))
    required_rank = 2 if model_type == "affine" else 1
    return np.linalg.matrix_rank(relative) >= required_rank


def _resolve_centers(cfg: CalibConfig):
    if (cfg.plan_center_px is None) != (cfg.read_center_px is None):
        raise ValueError("手动中心必须同时指定 pattern 中心和 STM 读回中心")
    if cfg.plan_center_px is None:
        return None, None
    try:
        plan_center = np.asarray(cfg.plan_center_px, dtype=np.float64)
        read_center = np.asarray(cfg.read_center_px, dtype=np.float64)
    except (TypeError, ValueError) as error:
        raise ValueError("中心必须为有限的 (X, Y) 像素坐标") from error
    if plan_center.shape != (2,) or read_center.shape != (2,) or not np.isfinite(np.r_[plan_center, read_center]).all():
        raise ValueError("中心必须为有限的 (X, Y) 像素坐标")
    return plan_center, read_center


def _check_transform(A: np.ndarray, t: np.ndarray) -> None:
    if not np.isfinite(A).all() or not np.isfinite(t).all():
        raise ValueError("拟合模型包含无效参数")
    if abs(np.linalg.det(A)) < 1e-10 or np.linalg.cond(A) > 1e6:
        raise ValueError("拟合模型不可逆或病态，无法生成补偿坐标")


def _match_indices(predicted: np.ndarray, read: np.ndarray, radius: float) -> Tuple[np.ndarray, np.ndarray]:
    return _assign(predicted, read, radius)


def _repeated_short_vectors(points, spacing, minimum_votes, tolerance):
    pairs = cKDTree(points).query_pairs(1.5*spacing, output_type="ndarray")
    differences = points[pairs[:, 1]] - points[pairs[:, 0]]
    lengths = np.linalg.norm(differences, axis=1)
    differences = differences[lengths > 0.5*spacing]
    # One half-plane counts an undirected pair once; signs are tested below.
    reverse = ((differences[:, 0] < -tolerance/2)
               | ((np.abs(differences[:, 0]) <= tolerance/2) & (differences[:, 1] < 0)))
    differences[reverse] *= -1
    vectors = []
    while len(differences) and len(vectors) < 8:
        tree = cKDTree(differences)
        counts = tree.query_ball_point(differences, tolerance, return_length=True)
        index = int(np.argmax(counts))
        if counts[index] < minimum_votes:
            break
        nearby = tree.query_ball_point(differences[index], tolerance)
        vector = np.median(differences[nearby], axis=0)
        vectors.append(vector)
        differences = differences[np.linalg.norm(differences-vector, axis=1) > tolerance]
    return vectors


def _centered_lattice_starts(plan, read, cfg, radius):
    """Recovery seeds for evidenced periodic dots, under a local affine prior.

    Repeated displacement vectors survive missing dots without estimating the
    center from their biased centroid. This does not identify arbitrary large
    rotations or square-lattice symmetries; the scan axes must already agree.
    """
    cp, cr = _resolve_centers(cfg)
    spacing = float(np.median(cKDTree(plan).query(plan, k=2)[0][:, 1]))
    plan_vectors = _repeated_short_vectors(
        plan, spacing, max(3, int(np.ceil(0.2*len(plan)))), max(0.5, min(1.0, 0.03*spacing)))
    plan_vectors.sort(key=lambda vector: np.linalg.norm(vector))
    if len(plan_vectors) < 2:
        return []
    p1 = plan_vectors[0]
    p2 = next((vector for vector in plan_vectors[1:]
               if abs(p1[0]*vector[1]-p1[1]*vector[0])
               > 0.2*np.linalg.norm(p1)*np.linalg.norm(vector)), None)
    if p2 is None:
        return []
    inverse_basis = np.linalg.inv(np.column_stack((p1, p2)))
    read_vectors = _repeated_short_vectors(
        read, spacing, 3, max(0.75, min(cfg.ransac_residual, 0.07*spacing)))
    seeds = []
    for r1 in read_vectors:
        for r2 in read_vectors:
            for sign1 in (-1, 1):
                for sign2 in (-1, 1):
                    A = np.column_stack((sign1*r1, sign2*r2)) @ inverse_basis
                    if cfg.distortion_type == "axis_scale":
                        A = np.diag(np.diag(A))
                    elif cfg.distortion_type == "similarity":
                        u, singular, vt = np.linalg.svd(A)
                        A = np.mean(singular)*(u @ vt)
                    if (np.linalg.det(A) <= 0 or np.linalg.cond(A) > 3
                            or np.linalg.norm(A-np.eye(2)) > 0.7):
                        continue
                    pi, ri = _assign((plan-cp) @ A.T+cr, read, radius)
                    if len(pi) < max(3, cfg.min_matches):
                        continue
                    residual = np.linalg.norm((plan[pi]-cp) @ A.T+cr-read[ri], axis=1)
                    seeds.append((len(pi), float(np.mean(residual)), A))
    seeds.sort(key=lambda item: (-item[0], item[1]))
    return [("manual_center_lattice", A, cr-A@cp) for _, _, A in seeds[:4]]


def _fit_pairs(src: np.ndarray, dst: np.ndarray, cfg: CalibConfig):
    model_class, min_samples = _MODELS[cfg.distortion_type]
    plan_center, read_center = _resolve_centers(cfg)
    locked = plan_center is not None
    fit_src, fit_dst = src, dst
    if locked:
        fit_src, fit_dst = src-plan_center, dst-read_center
        model_class = lambda: _CenteredLinearModel(cfg.distortion_type)
        min_samples = 2 if cfg.distortion_type == "affine" else 1
    minimum = max(min_samples, cfg.min_matches)
    if len(src) < minimum:
        raise ValueError("有效匹配点不足：需要至少 {} 个".format(minimum))
    if not _check_geometry(fit_src, cfg.distortion_type, centered=locked):
        raise ValueError("匹配点几何退化：该模型所需的 X/Y 方向信息不足")
    if locked and cfg.distortion_type == "translation":
        model = model_class()
        inliers = model.residuals(fit_src, fit_dst) <= cfg.ransac_residual
    elif len(src) == min_samples:
        model = model_class()
        if not model.estimate(fit_src, fit_dst):
            raise ValueError("无法拟合点对")
        inliers = np.ones(len(src), dtype=bool)
    else:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", UserWarning)
            model, inliers = ransac(
                (fit_src, fit_dst), model_class, min_samples=min_samples,
                residual_threshold=cfg.ransac_residual,
                max_trials=cfg.ransac_trials, rng=0,
                is_data_valid=lambda a, b: _check_geometry(a, cfg.distortion_type, centered=locked),
            )
    if model is None or inliers is None or int(inliers.sum()) < minimum:
        message = "手动中心约束下的内点不足或残差过大，请检查中心和对应关系" if locked else "稳健拟合的内点不足，需检查点对应、识别阈值和匹配半径"
        raise ValueError(message)
    if not _check_geometry(fit_src[inliers], cfg.distortion_type, centered=locked):
        raise ValueError("拟合内点几何退化")
    if not model.estimate(fit_src[inliers], fit_dst[inliers]):
        raise ValueError("无法用内点重新拟合模型")
    A, t = model.params[:2, :2].copy(), model.params[:2, 2].copy()
    if locked:
        t = read_center - A @ plan_center
    _check_transform(A, t)
    residuals = np.linalg.norm(src @ A.T + t - dst, axis=1)
    inliers = inliers & (residuals <= cfg.ransac_residual)
    if int(inliers.sum()) < minimum:
        raise ValueError("重新拟合后的有效内点不足")
    return A, t, inliers, residuals


def calibrate_once(plan_points: np.ndarray, read_image: np.ndarray, cfg: CalibConfig) -> Dict[str, Any]:
    """Fit a translation/axis-scale/similarity/affine map from dot locations.

    Phase correlation supplies a translation candidate and identity supplies a
    fallback. Matching uses predicted positions, but fitting always uses the
    original plan positions, retaining original plan/read indices throughout.
    Large rotation, nonlinear warps and periodic lattice-index ambiguity need
    additional registration or labeled anchors and are outside this method.
    With both centers supplied, every candidate fixes their correspondence;
    phase correlation and free translation are disabled. Local matching remains
    necessary after subtracting the selected center shift.
    """
    nonlinear_request = cfg.distortion_type in ("auto", "quadratic")
    geometry_type = "affine" if nonlinear_request else cfg.distortion_type
    if geometry_type not in _MODELS:
        raise ValueError("尚未实现此扭曲类型：{}".format(cfg.distortion_type))
    plan_center, read_center = _resolve_centers(cfg)
    locked = plan_center is not None
    if nonlinear_request and not locked:
        raise ValueError("自动/二次形变模式需要先手动选择 STM 读回中心")
    for region in cfg.exclude_regions_px:
        if len(region) != 4 or not np.isfinite(region).all() or region[0] > region[2] or region[1] > region[3]:
            raise ValueError("排除区域须为有限的 (左, 上, 右, 下) 像素坐标")
    for name in ("lowpass_sigma", "blob_sigma", "ransac_residual", "nearest_match_maxdist"):
        value = getattr(cfg, name)
        if not np.isfinite(value) or value <= 0:
            raise ValueError("{} 必须为正数".format(name))
    if not 0 < cfg.peak_thresh_quantile < 1:
        raise ValueError("峰值分位数必须在 0 和 1 之间")
    if not np.isfinite(cfg.min_match_fraction) or not 0 <= cfg.min_match_fraction <= 1:
        raise ValueError("最低可靠匹配比例必须在 0 和 1 之间")
    for name in ("peak_min_distance", "min_matches", "ransac_trials"):
        value = getattr(cfg, name)
        if not np.isfinite(value) or value < 1 or int(value) != value:
            raise ValueError("{} 必须为正整数".format(name))
    image, _ = _analysis_array(read_image, cfg.valid_mask)
    if tuple(cfg.scan_shape) != image.shape:
        raise ValueError("scan_shape 与读取图像的实际像素尺寸不一致")
    plan = np.asarray(plan_points, dtype=np.float64)
    minimum = max(cfg.min_matches, _MODELS[geometry_type][1])
    if plan.ndim != 2 or plan.shape[1] != 2 or len(plan) < minimum or not np.isfinite(plan).all():
        raise ValueError("计划坐标须为有限的 N×2 数组，且至少包含 {} 个点".format(minimum))
    if len(np.unique(plan, axis=0)) != len(plan):
        raise ValueError("计划中含有重复坐标，自动点匹配需要不同位置的点")
    if not _check_geometry(plan-plan_center if locked else plan, geometry_type, centered=locked):
        raise ValueError("计划点几何退化：该模型所需的二维信息不足")
    read = detect_points(image, cfg)
    if len(read) < minimum:
        raise ValueError("STM 图像仅识别出 {} 个候选点，至少需要 {} 个；请检查图像和识别参数".format(len(read), minimum))
    if nonlinear_request:
        from stm_nonlinear import calibrate_nonlinear
        return calibrate_nonlinear(plan, read, image, cfg)
    plan_image = gaussian_spot_image(plan, image.shape, sigma=cfg.blob_sigma)
    if locked:
        center_shift = read_center-plan_center
        candidates = [("manual_center", np.eye(2), center_shift.copy())]
        if cfg.distortion_type != "translation":
            # One extent-based start accommodates moderate XY scale changes.
            # All starts retain the exact manual center correspondence.
            extent_plan = np.quantile(np.abs(plan-plan_center), 0.75, axis=0)
            extent_read = np.quantile(np.abs(read-read_center), 0.75, axis=0)
            if np.all(extent_plan > 1e-12) and np.all(extent_read > 1e-12):
                scales = extent_read/extent_plan
                if cfg.distortion_type == "similarity":
                    scales[:] = np.sqrt(np.prod(scales))
                initial_A = np.diag(scales)
                candidates.append(("manual_center_extent", initial_A, read_center-initial_A@plan_center))
    else:
        center_shift = None
        candidates = [("identity", np.eye(2), np.zeros(2))]
    if not locked and plan_image.max() > 0:
        # The first image is the reference: this is the shift PLAN -> READ.
        shift_yx, _, _ = phase_cross_correlation(normalize_img(image, cfg.valid_mask), plan_image,
                                                upsample_factor=10, normalization=None)
        if np.isfinite(shift_yx).all():
            candidates.append(("phase", np.eye(2), np.asarray(shift_yx)[::-1]))
    final_minimum = max(minimum, int(np.ceil(cfg.min_match_fraction*len(plan))))
    solutions = []
    failures = []

    def starts():
        yield from candidates
        # Preserve the old fast path; only failed coverage invokes recovery.
        if locked and cfg.distortion_type in ("affine", "axis_scale", "similarity") and not any(s[0] >= final_minimum for s in solutions):
            yield from _centered_lattice_starts(plan, read, cfg, cfg.nearest_match_maxdist)

    for label, initial_A, offset in starts():
        A, t = initial_A.copy(), offset.copy()
        previous_pairs = None
        try:
            for _ in range(5):
                plan_ids, read_ids = _match_indices(plan @ A.T + t, read, cfg.nearest_match_maxdist)
                # Do not fit the predicted coordinates: they already contain A,t.
                A, t, inliers, residuals = _fit_pairs(plan[plan_ids], read[read_ids], cfg)
                pairs = np.column_stack((plan_ids, read_ids))
                if previous_pairs is not None and np.array_equal(pairs, previous_pairs):
                    break
                previous_pairs = pairs
            rmse = float(np.sqrt(np.mean(residuals[inliers]**2)))
            solutions.append((int(inliers.sum()), rmse, label, A, t, plan_ids, read_ids, inliers, residuals))
        except ValueError as error:
            failures.append(str(error))
    if not solutions:
        context = ("识别 {}/{} 点，所选读回中心 ({:.2f}, {:.2f}) px，残差门槛 {:.2f} px。".format(
            len(read), len(plan), read_center[0], read_center[1], cfg.ransac_residual) if locked else "")
        raise ValueError("校准失败：{}。{}请检查图像与计划点的对应关系；周期点阵可能存在整周期歧义".format("；".join(dict.fromkeys(failures)), context))
    count, rmse, label, A, t, plan_ids, read_ids, inliers, residuals = min(solutions, key=lambda s: (-s[0], s[1]))
    if count < final_minimum:
        raise ValueError("校准失败：可靠匹配 {}/{} ({:.1%})，要求至少 {} 个；请检查中心、点识别和对应关系".format(count, len(plan), count/len(plan), final_minimum))
    corrected = np.linalg.solve(A, (plan - t).T).T
    if not np.isfinite(corrected).all():
        raise ValueError("反变换得到无效坐标")
    predicted = plan @ A.T + t
    used_inliers = np.zeros(len(plan), dtype=bool)
    used_inliers[plan_ids[inliers]] = True
    result = {
        "corrected_points": corrected,
        "read_points": read,
        "plan_points": plan.copy(),
        "predicted_points": predicted,
        "A": A,
        "t": t,
        "plan_center": plan_center.copy() if locked else None,
        "read_center": read_center.copy() if locked else None,
        "center_shift": center_shift.copy() if locked else None,
        "center_locked": locked,
        "rmse_px": rmse,
        "median_abs_px": float(np.median(residuals[inliers])),
        "inliers": count,
        "match_fraction": count/len(plan),
        "missing_plan_indices": np.flatnonzero(~used_inliers),
        "n_read": len(read),
        "n_plan": len(plan),
        "matched_plan_indices": plan_ids,
        "matched_read_indices": read_ids,
        "inlier_plan_indices": plan_ids[inliers],
        "inlier_read_indices": read_ids[inliers],
        "used_inliers": used_inliers,
        "plan_image": plan_image,
        "pred_read": predicted,
        "diagnostic": "{} 模型；{} 初始化；内点 {}/{}。{}RMSE 为已有点对的拟合残差；实际补偿效果须再次写入并读回验证。周期点阵需检查整周期错配；当前自动匹配适用于中心对齐后的局部线性畸变。".format(cfg.distortion_type, label, count, len(plan), "已锁定所选中心对应，中心位移与仿射截距 t 分开记录。" if locked else ""),
    }
    if label == "manual_center_lattice":
        result["diagnostic"] += "点阵恢复初值采用坐标轴已对齐、仿射接近单位矩阵的先验（正行列式、条件数≤3、矩阵差范数≤0.7）。"
    return linear_result_metadata(result, cfg)
