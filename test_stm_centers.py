"""Synthetic checks for explicit center constraints and mixed XY distortion."""
import unittest
from unittest.mock import patch

import numpy as np

from stm_calibration import CalibConfig, _fit_pairs, calibrate_once
from test_stm_calibration import render_gaussians


class CenterCalibrationTests(unittest.TestCase):
    def setUp(self):
        self.plan_center = np.array([180.0, 180.0])
        self.read_center = np.array([320.0, 120.0])
        xx, yy = np.meshgrid(np.arange(8)*25.0-87.5, np.arange(8)*25.0-87.5)
        self.plan = np.column_stack((xx.ravel(), yy.ravel())) + self.plan_center
        self.shape = (384, 512)

    def config(self, model="affine", **kwargs):
        values = dict(scan_shape=self.shape, distortion_type=model,
                      plan_center_px=tuple(self.plan_center), read_center_px=tuple(self.read_center),
                      ransac_residual=0.5, nearest_match_maxdist=7.0,
                      min_matches=12, ransac_trials=500, peak_thresh_quantile=0.985)
        values.update(kwargs)
        return CalibConfig(**values)

    def mapped(self, A):
        return (self.plan-self.plan_center) @ A.T + self.read_center

    def check_inverse(self, result, A, atol=0.15):
        restored = (result["corrected_points"]-self.plan_center) @ A.T+self.read_center
        np.testing.assert_allclose(restored, self.plan, atol=atol)
        np.testing.assert_allclose(result["A"]@self.plan_center+result["t"], self.read_center, atol=1e-12)
        np.testing.assert_allclose(result["center_shift"], self.read_center-self.plan_center)
        self.assertTrue(result["center_locked"])

    def test_large_center_translation_and_mixed_affine(self):
        A = np.array([[1.075, 0.046], [-0.035, 0.952]])
        image = render_gaussians(self.mapped(A), shape=self.shape)
        with patch("stm_calibration.phase_cross_correlation", side_effect=AssertionError("must not replace center")):
            result = calibrate_once(self.plan, image, self.config())
        np.testing.assert_allclose(result["A"], A, atol=0.001)
        self.assertEqual(result["inliers"], len(self.plan))
        self.check_inverse(result, A)
        self.assertGreater(np.linalg.norm(result["center_shift"]-result["t"]), 1.0)

    def test_center_translation_is_fixed_without_free_parameters(self):
        A = np.eye(2)
        result = calibrate_once(self.plan, render_gaussians(self.mapped(A), shape=self.shape),
                                self.config("translation", nearest_match_maxdist=2.0))
        np.testing.assert_array_equal(result["A"], A)
        np.testing.assert_array_equal(result["t"], self.read_center-self.plan_center)
        self.check_inverse(result, A)

    def test_axis_scale_handles_different_xy_scales(self):
        A = np.diag([1.23, 0.81])
        result = calibrate_once(self.plan, render_gaussians(self.mapped(A), shape=self.shape),
                                self.config("axis_scale"))
        np.testing.assert_allclose(result["A"], A, atol=0.001)
        self.assertEqual(result["inliers"], len(self.plan))
        self.check_inverse(result, A)

    def test_centered_similarity_preserves_rotation_and_common_scale(self):
        angle = np.deg2rad(2.0)
        A = 1.035*np.array([[np.cos(angle), -np.sin(angle)], [np.sin(angle), np.cos(angle)]])
        result = calibrate_once(self.plan, render_gaussians(self.mapped(A), shape=self.shape),
                                self.config("similarity"))
        np.testing.assert_allclose(result["A"], A, atol=0.001)
        self.check_inverse(result, A)

    def test_wrong_center_is_not_absorbed_into_free_translation(self):
        A = np.array([[1.035, 0.022], [-0.026, 0.977]])
        wrong_center = self.read_center + [4.0, -5.0]
        cfg = self.config(read_center_px=tuple(wrong_center), nearest_match_maxdist=10)
        with self.assertRaisesRegex(ValueError, "中心"):
            _fit_pairs(self.plan, self.mapped(A), cfg)
        with patch("stm_calibration.phase_cross_correlation", side_effect=AssertionError("must not ignore wrong center")):
            with self.assertRaises(ValueError):
                calibrate_once(self.plan, render_gaussians(self.mapped(A), shape=self.shape), cfg)

    def test_small_center_error_remains_in_residual_not_free_intercept(self):
        offset = np.array([0.12, -0.09])
        A, t, inliers, residuals = _fit_pairs(
            self.plan, self.mapped(np.eye(2))+offset, self.config())
        np.testing.assert_allclose(A@self.plan_center+t, self.read_center, atol=1e-12)
        self.assertTrue(inliers.all())
        self.assertGreater(float(np.sqrt(np.mean(residuals**2))), 0.14)

    def test_missing_dots_and_noisy_readout(self):
        rng = np.random.default_rng(21)
        A = np.array([[1.04, 0.027], [-0.02, 0.97]])
        keep = np.arange(len(self.plan)) % 7 != 0
        read = self.mapped(A)[keep] + rng.normal(0, 0.07, (int(keep.sum()), 2))
        image = render_gaussians(read, shape=self.shape)
        image += rng.normal(0, 0.003, self.shape)
        result = calibrate_once(self.plan, image, self.config())
        np.testing.assert_allclose(result["A"], A, atol=0.001)
        np.testing.assert_array_equal(np.sort(result["inlier_plan_indices"]), np.flatnonzero(keep))
        self.check_inverse(result, A, atol=0.2)

    def test_forty_percent_real_dots_with_false_detections(self):
        rng = np.random.default_rng(37)
        A = np.array([[1.085, 0.045], [-0.03, 0.94]])
        keep_ids = np.sort(rng.choice(len(self.plan), 26, replace=False))
        read = self.mapped(A)[keep_ids] + rng.normal(0, 0.04, (26, 2))
        false_dots = np.array([[40, 40], [75, 300], [460, 300], [460, 180]])
        image = render_gaussians(np.vstack((read, false_dots)), shape=self.shape)
        cfg = self.config(min_matches=3, min_match_fraction=0.4)
        result = calibrate_once(self.plan, image, cfg)
        self.assertEqual(result["inliers"], 26)
        self.assertEqual(result["match_fraction"], 26/64)
        np.testing.assert_array_equal(np.sort(result["inlier_plan_indices"]), keep_ids)
        np.testing.assert_array_equal(result["missing_plan_indices"], np.setdiff1d(np.arange(64), keep_ids))
        self.assertEqual(result["corrected_points"].shape, (64, 2))
        self.check_inverse(result, A, atol=0.2)

    def test_fewer_than_forty_percent_is_rejected_only_after_fit(self):
        keep_ids = np.arange(0, len(self.plan), 3)
        image = render_gaussians(self.mapped(np.eye(2))[keep_ids], shape=self.shape)
        with self.assertRaisesRegex(ValueError, "可靠匹配 22/64.*至少 26"):
            calibrate_once(self.plan, image, self.config("translation", min_matches=3, min_match_fraction=0.4))

    def test_forty_percent_boundary_rejects_twenty_five_and_accepts_twenty_six(self):
        keep_ids = np.sort(np.random.default_rng(8).choice(64, 26, replace=False))
        read = self.mapped(np.eye(2))[keep_ids]
        image_25 = render_gaussians(read[:25], shape=self.shape)
        unguarded = calibrate_once(self.plan, image_25,
                                  self.config("translation", min_matches=3, min_match_fraction=0))
        self.assertEqual(unguarded["inliers"], 25)
        self.assertLess(unguarded["rmse_px"], 0.05)
        self.assertEqual(unguarded["match_fraction"], 25/64)
        cfg = self.config("translation", min_matches=3, min_match_fraction=0.4)
        with self.assertRaisesRegex(ValueError, "可靠匹配 25/64.*至少 26"):
            calibrate_once(self.plan, image_25, cfg)
        result = calibrate_once(self.plan, render_gaussians(read, shape=self.shape), cfg)
        self.assertEqual(result["inliers"], 26)
        self.assertEqual(result["match_fraction"], 26/64)
        self.assertLess(result["rmse_px"], 0.05)

    def test_invalid_match_fraction_is_rejected(self):
        for fraction in [-0.1, 1.1, np.inf, np.nan]:
            with self.subTest(fraction=fraction), self.assertRaisesRegex(ValueError, "匹配比例"):
                calibrate_once(self.plan, np.zeros(self.shape), self.config(min_match_fraction=fraction))

    def test_one_sided_and_nonfinite_centers_are_rejected(self):
        cases = [dict(plan_center_px=None), dict(read_center_px=None),
                 dict(read_center_px=(np.nan, 0)), dict(plan_center_px=(0, np.inf)),
                 dict(read_center_px=(1, 2, 3)), dict(plan_center_px=1),
                 dict(plan_center_px=("bad", 1))]
        for kwargs in cases:
            with self.subTest(kwargs=kwargs), self.assertRaisesRegex(ValueError, "中心"):
                calibrate_once(self.plan, np.zeros(self.shape), self.config(**kwargs))

    def test_centered_axis_scale_requires_information_on_both_axes(self):
        line = np.column_stack((np.arange(20)*5.0+100, np.full(20, self.plan_center[1])))
        with self.assertRaisesRegex(ValueError, "几何退化"):
            _fit_pairs(line, line-self.plan_center+self.read_center, self.config("axis_scale"))

    def test_noninvertible_centered_fit_is_rejected(self):
        with self.assertRaisesRegex(ValueError, "不可逆"):
            _fit_pairs(self.plan, self.mapped(np.diag([1.0, 0.0])), self.config("axis_scale"))

    def test_axis_scale_without_center_keeps_free_translation(self):
        A = np.diag([1.02, 0.985])
        t = np.array([1.4, -2.1])
        cfg = self.config("axis_scale", plan_center_px=None, read_center_px=None)
        result = calibrate_once(self.plan, render_gaussians(self.plan@A.T+t, shape=self.shape), cfg)
        np.testing.assert_allclose(result["A"], A, atol=0.001)
        np.testing.assert_allclose(result["t"], t, atol=0.1)
        self.assertFalse(result["center_locked"])
        self.assertIsNone(result["plan_center"])
        self.assertIsNone(result["read_center"])
        self.assertIsNone(result["center_shift"])


if __name__ == "__main__":
    unittest.main()
