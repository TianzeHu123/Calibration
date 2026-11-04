"""Synthetic image observations, with no planned lattice passed to the detector."""
import json
import unittest
from unittest.mock import patch

import numpy as np
from scipy.spatial.distance import cdist

from stm_auto_detection import auto_detection
from stm_binary import binary_detection


def spots(shape, positions, amplitudes=8., widths=2., noise=.08, seed=42):
    yy, xx = np.indices(shape)
    image = .003*xx + .002*yy
    for (x, y), amplitude, width in zip(positions,
            np.broadcast_to(amplitudes, (len(positions),)),
            np.broadcast_to(widths, (len(positions),))):
        image = image + amplitude * np.exp(-((xx-x)**2 + (yy-y)**2)/(2*width**2))
    return image + np.random.default_rng(seed).normal(0., noise, shape)


class AutoDetectionTests(unittest.TestCase):
    def assert_locations(self, result, expected, tolerance=.8):
        points = result["points"]
        self.assertEqual(len(points), len(expected), result["report"])
        distances = cdist(points, np.asarray(expected))
        self.assertLess(float(distances.min(axis=0).max()), tolerance)
        self.assertEqual(len(set(distances.argmin(axis=1))), len(expected))

    def test_varied_brightness_size_and_background(self):
        expected = [(22, 24), (58, 24), (95, 24), (22, 68), (58, 68), (95, 68)]
        image = spots((112, 128), expected, amplitudes=[4, 8, 14, 6, 12, 8],
                      widths=[1.6, 2.2, 3.4, 3.0, 1.8, 2.5])
        result = auto_detection(image)
        self.assert_locations(result, expected)
        binary = binary_detection(image, threshold_percent=70, min_area=20, max_area=400)
        self.assertLess(len(binary["points"]), len(expected))
        self.assertEqual(len(result["point_support"]), len(expected))
        json.dumps(result["point_support"], allow_nan=False)
        json.dumps(result["report"], allow_nan=False)

    def test_missing_sixty_percent_is_not_filled_from_grid(self):
        plan = [(20+22*x, 20+22*y) for y in range(8) for x in range(8)]
        kept = sorted(np.random.default_rng(11).choice(64, size=26, replace=False))
        observed = [plan[i] for i in kept]
        image = spots((200, 200), observed, widths=2.)
        result = auto_detection(image)
        self.assert_locations(result, observed)
        self.assertFalse(result["report"]["uses_planned_points"])

    def test_dark_spots_and_explicit_polarity(self):
        expected = [(28, 30), (65, 30), (28, 68), (65, 68)]
        image = -spots((100, 100), expected)
        self.assert_locations(auto_detection(image, polarity="dark", threshold_percent=30),
                              expected)
        self.assertEqual(len(auto_detection(image, polarity="bright")["points"]), 0)

    def test_close_spots_are_not_averaged_into_a_midpoint(self):
        expected = [(45, 50), (53, 50), (88, 50)]
        image = spots((110, 130), expected, widths=1.5, noise=.04)
        result = auto_detection(image, min_area=8, max_area=200)
        self.assert_locations(result, expected)
        self.assertTrue(np.all(np.linalg.norm(result["points"]-[49, 50], axis=1) > 3))

    def test_noninteger_centers_use_measured_subpixel_locations(self):
        expected = [(25.3, 27.65), (63.7, 29.2), (43.25, 72.75)]
        image = spots((110, 110), expected, widths=[1.8, 2.4, 3.1], noise=.03)
        result = auto_detection(image)
        self.assert_locations(result, expected, tolerance=.45)
        self.assertTrue(np.any(np.abs(result["points"]-np.round(result["points"])) > .05))

    def test_unequal_close_lobes_keep_two_observed_locations(self):
        expected = [(41.2, 51.4), (49.6, 51.1)]
        image = spots((105, 115), expected, widths=[1.4, 1.7],
                      amplitudes=[15., 7.], noise=.025)
        result = auto_detection(image, min_area=8, max_area=200)
        self.assert_locations(result, expected, tolerance=.6)
        self.assertTrue(np.all(np.linalg.norm(result["points"]-[45.4, 51.25], axis=1) > 3))

    def test_stable_thresholds_work_when_log_has_no_usable_evidence(self):
        image = spots((100, 100), [(50, 50)], noise=.01)
        with patch("stm_auto_detection.ndi.gaussian_laplace", return_value=np.zeros_like(image)):
            result = auto_detection(image)
        self.assert_locations(result, [(50, 50)])
        self.assertEqual(result["point_support"][0]["methods"], ["binary"])
        self.assertTrue(result["point_support"][0]["isolated_raw_peak"])

    def test_stable_merged_binary_component_without_a_peak_is_review_only(self):
        yy, xx = np.indices((100, 100))
        image = np.zeros((100, 100))
        for x in (44, 56):
            image[(xx-x)**2+(yy-50)**2 <= 9] = 10.
        image[49:52, 44:57] = 10.
        with patch("stm_auto_detection.ndi.gaussian_laplace", return_value=np.zeros_like(image)):
            result = auto_detection(image)
        self.assertEqual(result["points"].shape, (0, 2))
        self.assertGreater(len(result["review_points"]), 0)

    def test_invalid_pixel_between_core_and_ring_rejects_local_evidence(self):
        image = spots((100, 100), [(50, 50)], noise=.01)
        valid = np.ones(image.shape, dtype=bool)
        valid[50, 53] = False
        self.assertEqual(auto_detection(image, valid)["points"].shape, (0, 2))

    def test_invalid_pixels_and_exclusions_cannot_create_measurements(self):
        expected = [(65, 65)]
        image = spots((100, 100), [(25, 25), (65, 65)], noise=.02)
        valid = np.ones(image.shape, dtype=bool)
        valid[24:27, 24:27] = False
        baseline = auto_detection(image, valid, ((74, 14, 84, 24),))
        image[24:27, 24:27] = 1e20
        image[14:25, 74:85] = 1e30
        result = auto_detection(image, valid, ((74, 14, 84, 24),))
        self.assert_locations(result, expected)
        np.testing.assert_array_equal(baseline["points"], result["points"])
        np.testing.assert_array_equal(baseline["mask"], result["mask"])

    def test_features_cut_by_frame_or_invalid_boundary_are_rejected(self):
        image = spots((90, 90), [(1, 25), (30, 30), (65, 65)], noise=.01)
        valid = np.ones(image.shape, dtype=bool)
        valid[28:32, 33] = False
        self.assert_locations(auto_detection(image, valid), [(65, 65)])

    def test_original_image_and_validity_remain_unchanged(self):
        image = spots((90, 90), [(35, 35)])
        image[4, 4] = np.nan
        valid = np.ones(image.shape, dtype=bool)
        valid[5, 5] = False
        original, original_mask = image.copy(), valid.copy()
        auto_detection(image, valid, ((15, 65, 20, 70),))
        np.testing.assert_array_equal(image, original)
        np.testing.assert_array_equal(valid, original_mask)

    def test_constant_and_unstructured_noise_have_no_accepted_points(self):
        for image in [np.zeros((100, 100)), np.full((100, 100), 4.)] + [
                np.random.default_rng(seed).normal(size=(128, 128)) for seed in range(4)]:
            with self.subTest(maximum=image.max()):
                self.assertEqual(auto_detection(image)["points"].shape, (0, 2))

    def test_long_diagonal_and_axis_aligned_scratches_are_not_spots(self):
        for direction in ("diagonal", "vertical", "horizontal"):
            image = np.zeros((128, 128))
            for k in range(20, 108):
                if direction == "diagonal":
                    image[k, k-2:k+3] = 10.
                elif direction == "vertical":
                    image[k, 57:62] = 10.
                else:
                    image[57:62, k] = 10.
            image += np.random.default_rng(1).normal(0, .02, image.shape)
            with self.subTest(direction=direction):
                self.assertEqual(auto_detection(image)["points"].shape, (0, 2))

    def test_each_setting_votes_once_and_endpoint_thresholds_are_unique(self):
        image = spots((100, 100), [(50, 50)], noise=.02)
        result = auto_detection(image, threshold_percent=100)
        self.assert_locations(result, [(50, 50)])
        settings = result["report"]["thresholds_percent"]
        self.assertEqual(len(settings), len(set(settings)))
        for evidence in result["point_support"]:
            self.assertEqual(evidence["threshold_count"],
                             len(set(evidence["binary_thresholds_percent"])))
            self.assertEqual(evidence["scale_count"], len(set(evidence["log_sigmas_px"])))
            self.assertEqual(evidence["support_count"],
                             evidence["threshold_count"] + evidence["scale_count"])

    def test_positive_affine_intensity_changes_preserve_locations(self):
        image = spots((100, 110), [(30, 30), (75, 65)], amplitudes=[4., 12.])
        reference = auto_detection(image)
        transformed = auto_detection(image*1e-6 + 5.)
        np.testing.assert_allclose(reference["points"], transformed["points"], atol=1e-6)

    def test_invalid_settings_use_existing_validation(self):
        for kwargs in ({"polarity": "auto"}, {"threshold_percent": 101},
                       {"min_area": 0}, {"max_area": 2}, {"min_area": 1.5}):
            with self.subTest(kwargs=kwargs), self.assertRaises(ValueError):
                auto_detection(np.zeros((50, 50)), **kwargs)


if __name__ == "__main__":
    unittest.main()
