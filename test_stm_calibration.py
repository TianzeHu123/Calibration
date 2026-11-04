"""Synthetic checks of coordinate direction, inverse compensation and image I/O."""
import os
import tempfile
import unittest

import numpy as np
from PIL import Image

from stm_calibration import CalibConfig, calibrate_once, detect_points, load_any_image, normalize_img


def render_gaussians(points, shape=(150, 220), sigma=1.15):
    yy, xx = np.mgrid[:shape[0], :shape[1]]
    image = np.zeros(shape, dtype=float)
    for x, y in points:
        image += np.exp(-((xx-x)**2 + (yy-y)**2)/(2*sigma*sigma))
    return image


def plan_points():
    xx, yy = np.meshgrid(np.arange(25.0, 192.0, 23.0), np.arange(22.0, 129.0, 21.0))
    return np.column_stack((xx.ravel(), yy.ravel()))


class CalibrationTests(unittest.TestCase):
    def config(self, model="affine", **kwargs):
        values = dict(scan_shape=(150, 220), distortion_type=model,
                      peak_thresh_quantile=0.975, nearest_match_maxdist=8,
                      ransac_residual=0.5, min_matches=12, ransac_trials=500)
        values.update(kwargs)
        return CalibConfig(**values)

    def test_detect_preserves_xy_in_rectangular_image(self):
        target = np.array([[158.25, 42.7]])
        image = render_gaussians(target)
        points = detect_points(image, self.config())
        self.assertEqual(points.shape, (1, 2))
        np.testing.assert_allclose(points, target, atol=0.08)

    def test_phase_translation_has_plan_to_read_sign(self):
        plan = plan_points()
        translation = np.array([7.25, -3.7])
        result = calibrate_once(plan, render_gaussians(plan+translation),
                                self.config("translation", nearest_match_maxdist=2.5))
        np.testing.assert_allclose(result["t"], translation, atol=0.08)
        np.testing.assert_allclose(result["A"], np.eye(2), atol=1e-12)
        np.testing.assert_allclose(result["corrected_points"] + translation, plan, atol=0.08)
        self.assertEqual(result["inliers"], len(plan))

    def test_similarity_inverse_compensates(self):
        plan = plan_points()
        angle = np.deg2rad(1.5)
        A = 1.02*np.array([[np.cos(angle), -np.sin(angle)], [np.sin(angle), np.cos(angle)]])
        t = np.array([2.0, -2.5])
        result = calibrate_once(plan, render_gaussians(plan@A.T+t), self.config("similarity"))
        np.testing.assert_allclose(result["A"], A, atol=0.001)
        np.testing.assert_allclose(result["t"], t, atol=0.08)
        np.testing.assert_allclose(result["corrected_points"]@A.T+t, plan, atol=0.1)

    def test_asymmetric_affine_fits_original_plan_and_reports_fit_residual(self):
        plan = plan_points()
        A = np.array([[1.025, 0.024], [-0.018, 0.982]])
        t = np.array([2.65, -1.7])
        read = plan@A.T+t
        result = calibrate_once(plan, render_gaussians(read), self.config())
        np.testing.assert_allclose(result["A"], A, atol=0.001)
        np.testing.assert_allclose(result["t"], t, atol=0.08)
        np.testing.assert_allclose(result["corrected_points"]@A.T+t, plan, atol=0.1)
        np.testing.assert_allclose(result["predicted_points"], read, atol=0.1)
        self.assertGreater(np.linalg.norm(result["predicted_points"]-plan), 1.0)
        source = plan[result["inlier_plan_indices"]]
        observed = result["read_points"][result["inlier_read_indices"]]
        expected_rmse = np.sqrt(np.mean(np.sum((source@result["A"].T+result["t"]-observed)**2, axis=1)))
        self.assertAlmostEqual(result["rmse_px"], expected_rmse)
        self.assertLess(result["rmse_px"], 0.1)
        np.testing.assert_array_equal(plan, result["plan_points"])

    def test_missing_and_extra_dots_keep_original_indices(self):
        plan = plan_points()
        translation = np.array([2.2, -1.4])
        keep = np.arange(len(plan)) % 7 != 0
        observed = np.vstack((plan[keep]+translation, [[12.0, 60.0], [200.0, 125.0]]))
        result = calibrate_once(plan, render_gaussians(observed), self.config("translation"))
        np.testing.assert_allclose(result["t"], translation, atol=0.08)
        self.assertEqual(result["inliers"], int(keep.sum()))
        np.testing.assert_array_equal(np.sort(result["inlier_plan_indices"]), np.flatnonzero(keep))

    def test_blank_image_does_not_return_identity_success(self):
        with self.assertRaisesRegex(ValueError, "识别出 0 个"):
            calibrate_once(plan_points(), np.zeros((150, 220)), self.config())

    def test_collinear_affine_is_rejected(self):
        plan = np.column_stack((np.arange(20, 180, 10), np.full(16, 50)))
        with self.assertRaisesRegex(ValueError, "几何退化"):
            calibrate_once(plan, render_gaussians(plan), self.config())

    def test_unknown_model_is_rejected(self):
        with self.assertRaisesRegex(ValueError, "尚未实现"):
            calibrate_once(plan_points(), np.zeros((150, 220)), self.config("tps"))

    def test_wrong_shape_is_rejected(self):
        with self.assertRaisesRegex(ValueError, "像素尺寸不一致"):
            calibrate_once(plan_points(), np.zeros((150, 219)), self.config())


class ImageLoadingTests(unittest.TestCase):
    def test_color_png_uses_green_and_blue_as_well_as_red(self):
        pixels = np.zeros((8, 9, 3), dtype=np.uint8)
        pixels[2, 4] = [0, 255, 0]
        pixels[3, 5] = [0, 0, 255]
        with tempfile.TemporaryDirectory() as folder:
            path = os.path.join(folder, "color.png")
            Image.fromarray(pixels).save(path)
            loaded = load_any_image(path)
        self.assertEqual(loaded.shape, (8, 9))
        self.assertAlmostEqual(loaded[2, 4], 255*0.7152)
        self.assertAlmostEqual(loaded[3, 5], 255*0.0722)

    def test_tiff_retains_16_bit_values(self):
        pixels = np.array([[0, 65535], [1234, 43210]], dtype=np.uint16)
        with tempfile.TemporaryDirectory() as folder:
            path = os.path.join(folder, "height.tiff")
            Image.fromarray(pixels).save(path)
            loaded = load_any_image(path)
        np.testing.assert_array_equal(loaded, pixels)

    def test_jpg_and_numpy_inputs(self):
        pixels = np.arange(400, dtype=np.uint16).reshape(20, 20)
        with tempfile.TemporaryDirectory() as folder:
            for extension in ("npy", "npz"):
                path = os.path.join(folder, "height."+extension)
                if extension == "npy":
                    np.save(path, pixels)
                else:
                    np.savez(path, image=pixels)
                np.testing.assert_array_equal(load_any_image(path), pixels)
            path = os.path.join(folder, "height.jpg")
            Image.fromarray(np.full((20, 20), 120, dtype=np.uint8)).save(path)
            np.testing.assert_allclose(load_any_image(path), 120, atol=1)

    def test_multiple_tiff_pages_are_explicitly_rejected(self):
        frame = Image.fromarray(np.zeros((8, 9), dtype=np.uint16))
        with tempfile.TemporaryDirectory() as folder:
            path = os.path.join(folder, "stack.tif")
            frame.save(path, save_all=True, append_images=[frame])
            with self.assertRaisesRegex(ValueError, "多页/多帧"):
                load_any_image(path)

    def test_sparse_and_tiny_height_values_do_not_normalize_to_blank(self):
        image = np.zeros((100, 100))
        image[40, 70] = 1e-12
        result = normalize_img(image)
        self.assertEqual(result[40, 70], 1.0)
        self.assertEqual(result[20, 30], 0.0)

    def test_nonfinite_pixels_are_rejected(self):
        with self.assertRaisesRegex(ValueError, "NaN"):
            normalize_img(np.array([[0.0, 1.0], [np.nan, 1.0]]))


if __name__ == "__main__":
    unittest.main()
