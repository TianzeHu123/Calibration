"""Correspondence regressions with independently known missing lattice points."""
import unittest
from unittest.mock import patch

import numpy as np

from stm_calibration import CalibConfig, _match_indices, calibrate_once
from test_stm_calibration import render_gaussians


class MatchingInitializationTests(unittest.TestCase):
    def setUp(self):
        self.center = np.array([255.5, 255.5])
        xx, yy = np.meshgrid(np.arange(8) * 35.0 - 122.5,
                             np.arange(8) * 35.0 - 122.5)
        self.plan = np.column_stack((xx.ravel(), yy.ravel())) + self.center
        self.ids = np.sort(np.random.default_rng(0).choice(64, 26, replace=False))

    def config(self, kind):
        return CalibConfig(distortion_type=kind, min_matches=3,
                           min_match_fraction=.4, ransac_trials=300,
                           plan_center_px=tuple(self.center),
                           read_center_px=tuple(self.center))

    def test_forty_percent_anisotropic_scale_with_exact_center(self):
        A = np.diag([1.15, .85])
        read = (self.plan[self.ids] - self.center) @ A.T + self.center
        for kind in ("affine", "axis_scale", "auto"):
            with self.subTest(kind=kind), patch("stm_calibration.detect_points", return_value=read):
                result = calibrate_once(self.plan, np.zeros((512, 512)), self.config(kind))
                self.assertEqual(result["inliers"], 26)
                np.testing.assert_allclose(result["A"], A, atol=1e-6)
                np.testing.assert_array_equal(np.sort(result["inlier_plan_indices"]), self.ids)
                np.testing.assert_allclose(result["A"] @ self.center + result["t"], self.center, atol=1e-10)

    def test_missing_rotated_lattice_with_noise_and_extra_dots(self):
        angle = np.deg2rad(10)
        A = np.array([[np.cos(angle), -np.sin(angle)],
                      [np.sin(angle), np.cos(angle)]])
        points = (self.plan[self.ids] - self.center) @ A.T + self.center
        points += np.random.default_rng(10).normal(0, .04, points.shape)
        read = np.vstack((points, [[40, 40], [75, 440], [460, 300], [460, 180]]))
        for kind in ("affine", "similarity", "auto"):
            with self.subTest(kind=kind), patch("stm_calibration.detect_points", return_value=read):
                result = calibrate_once(self.plan, np.zeros((512, 512)), self.config(kind))
                self.assertEqual(result["inliers"], 26)
                np.testing.assert_allclose(result["A"], A, atol=.001)
                np.testing.assert_array_equal(np.sort(result["inlier_plan_indices"]), self.ids)

    def test_rendered_image_reaches_same_missing_point_correspondence(self):
        A = np.diag([1.15, .85])
        read = (self.plan[self.ids] - self.center) @ A.T + self.center
        image = render_gaussians(read, shape=(512, 512))
        result = calibrate_once(self.plan, image, self.config("auto"))
        self.assertEqual(result["inliers"], 26)
        np.testing.assert_allclose(result["A"], A, atol=.001)
        np.testing.assert_array_equal(np.sort(result["inlier_plan_indices"]), self.ids)

    def test_next_nearest_available_point_is_used(self):
        predicted = np.array([[0., 0.], [.15, 0.]])
        read = np.array([[.05, 0.], [.4, 0.]])
        plan_ids, read_ids = _match_indices(predicted, read, .35)
        self.assertEqual(len(plan_ids), 2)
        self.assertEqual(len(np.unique(read_ids)), 2)
        self.assertTrue(np.all(np.linalg.norm(predicted[plan_ids] - read[read_ids], axis=1) <= .35))


if __name__ == "__main__":
    unittest.main()
