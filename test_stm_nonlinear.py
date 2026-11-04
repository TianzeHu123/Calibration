"""Checks for center-locked curvature with missing dots and safe inversion."""
import json
import unittest
from unittest.mock import patch

import numpy as np

from stm_calibration import CalibConfig, calibrate_once, evaluate_forward, assess_export, detect_points
from stm_nonlinear import _model, _inverse, _assign
from test_stm_calibration import render_gaussians


class NonlinearCalibrationTests(unittest.TestCase):
    def setUp(self):
        xx, yy = np.meshgrid(np.linspace(100, 380, 8), np.linspace(100, 380, 8))
        self.plan = np.column_stack((xx.ravel(), yy.ravel()))
        self.cp = self.plan.mean(axis=0)
        self.shape = (512, 512)
        self.cfg = CalibConfig(scan_shape=self.shape, distortion_type="auto",
                               plan_center_px=tuple(self.cp), read_center_px=tuple(self.cp),
                               min_matches=3, min_match_fraction=.4, nearest_match_maxdist=12,
                               ransac_residual=.7, ransac_trials=200)
        self.affine = np.array([[1.01, .01], [-.008, .99]])
        self.B = np.array([[3., 2., -1.], [-1., 1.5, 3.]])
        self.model = _model(self.affine, self.B, self.cp, self.cp, [140., 140.], self.shape, "quadratic")
        # Deliberately include corners and all sides, not merely 26 random dots.
        self.keep = np.array([0, 2, 5, 7, 8, 11, 14, 16, 19, 22, 24, 27, 30,
                              33, 36, 39, 41, 44, 47, 49, 52, 55, 56, 58, 61, 63])

    def calibrate(self, read, cfg=None):
        with patch("stm_calibration.detect_points", return_value=read):
            return calibrate_once(self.plan, np.zeros(self.shape), cfg or self.cfg)

    def test_auto_selects_curvature_at_forty_percent_with_false_dots(self):
        rng = np.random.default_rng(31)
        read = evaluate_forward(self.model, self.plan[self.keep])+rng.normal(0, .025, (26, 2))
        read = np.vstack((read, [[20, 20], [480, 480], [240, 30]]))
        result = self.calibrate(read)
        self.assertEqual(result["selected_model"], "quadratic")
        self.assertEqual(result["inliers"], 26)
        np.testing.assert_array_equal(np.sort(result["inlier_plan_indices"]), self.keep)
        self.assertTrue(result["validation"]["cross_validation"]["accepted"])
        self.assertTrue(result["export_allowed"], result["export_blockers"])
        np.testing.assert_allclose(evaluate_forward(result["model_data"], result["corrected_points"]), self.plan, atol=1e-4)
        np.testing.assert_allclose(evaluate_forward(result["model_data"], self.cp[None]), self.cp[None], atol=1e-12)
        self.assertEqual(len(result["corrected_points"]), 64)

    def test_auto_falls_back_for_noisy_affine(self):
        rng = np.random.default_rng(9)
        read = (self.plan[self.keep]-self.cp)@self.affine.T+self.cp+rng.normal(0, .06, (26, 2))
        result = self.calibrate(read)
        self.assertEqual(result["selected_model"], "affine")
        self.assertFalse(result["validation"]["cross_validation"]["accepted"])

    def test_curved_image_detection_pipeline(self):
        image = render_gaussians(evaluate_forward(self.model, self.plan[self.keep]), shape=self.shape)
        result = calibrate_once(self.plan, image, self.cfg)
        self.assertEqual(result["selected_model"], "quadratic")
        self.assertEqual(result["inliers"], 26)
        self.assertLess(result["rmse_px"], .15)

    def test_clustered_matches_do_not_enable_full_field_export(self):
        keep = np.arange(26)
        result = self.calibrate(self.plan[keep])
        self.assertEqual(result["selected_model"], "affine")
        self.assertFalse(result["export_allowed"])
        self.assertTrue(any("空间分布" in b for b in result["export_blockers"]))

    def test_25_points_still_fail_fraction_threshold(self):
        with self.assertRaisesRegex(ValueError, "至少 26"):
            self.calibrate(self.plan[self.keep[:-1]])

    def test_requires_center_and_excludes_selected_regions(self):
        cfg = CalibConfig(scan_shape=self.shape, distortion_type="auto")
        with self.assertRaisesRegex(ValueError, "中心"):
            self.calibrate(self.plan, cfg)
        points = np.array([[80., 80.], [160., 160.], [250., 250.]])
        cfg.exclude_regions_px = ((60, 60, 100, 100),)
        detected = detect_points(render_gaussians(points, shape=self.shape), cfg)
        self.assertEqual(len(detected), 2)
        self.assertGreater(detected[:, 0].min(), 100)

    def test_unmatched_assignment_does_not_force_noise(self):
        pi, ri = _assign(np.array([[0., 0.], [1., 0.], [20., 20.]]), np.array([[.1, 0.], [21., 20.]]), 1.5)
        np.testing.assert_array_equal(pi, [0, 2])
        self.assertEqual(len(np.unique(ri)), 2)

    def test_fold_and_unreachable_inverse_are_rejected(self):
        result = self.calibrate(self.plan[self.keep])
        result["model_data"]["B"] = [[-200., 0., 0.], [0., 0., 0.]]
        result["model_data"]["model_type"] = "quadratic"
        result["model_data"]["scale"] = [140., 140.]
        assessment = assess_export(result, self.plan)
        self.assertFalse(assessment["allowed"])
        self.assertTrue(any("折叠" in b for b in assessment["blockers"]))
        moved = _model(np.eye(2), np.zeros((2, 3)), self.cp, self.cp+[500, 0], [140, 140], self.shape, "quadratic")
        _, blockers = _inverse(moved, self.plan)
        self.assertTrue(blockers)

    def test_saved_model_and_quantized_coordinates(self):
        result = self.calibrate(evaluate_forward(self.model, self.plan[self.keep]))
        model = json.loads(json.dumps(result["model_data"], allow_nan=False))
        np.testing.assert_allclose(evaluate_forward(model, self.plan), result["predicted_points"])
        assessment = assess_export(result, np.round(result["corrected_points"]), quantization_step_px=[1, 1])
        self.assertTrue(assessment["allowed"], assessment["blockers"])
        self.assertLess(assessment["roundtrip_max_px"], assessment["quantized_roundtrip_tolerance_px"])
        bad = result["corrected_points"].copy()
        bad[0] += [10, 0]
        self.assertFalse(assess_export(result, bad)["allowed"])


if __name__ == "__main__":
    unittest.main()
