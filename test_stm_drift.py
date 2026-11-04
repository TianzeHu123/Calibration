"""Drift measurements against independently located synthetic image features."""
import json
import unittest
from unittest.mock import patch

import numpy as np
from scipy.ndimage import gaussian_filter

from stm_drift import measure_translation, estimate_drift


def landmarks(shape=(128, 128), shift_xy=(0., 0.)):
    """Analytically shifted spots, rather than shifting an image with our code."""
    yy, xx = np.indices(shape)
    rng = np.random.default_rng(71)
    image = np.zeros(shape, dtype=float)
    for x, y, amplitude, width in zip(rng.uniform(16, shape[1]-16, 24),
                                     rng.uniform(16, shape[0]-16, 24),
                                     rng.uniform(.3, 1.4, 24), rng.uniform(1.5, 3., 24)):
        image += amplitude*np.exp(-((xx-x-shift_xy[0])**2+(yy-y-shift_xy[1])**2)/(2*width**2))
    return image


def periodic(shift_xy=(0., 0.)):
    yy, xx = np.indices((96, 96))
    return np.sin(2*np.pi*(xx-shift_xy[0])/16)+np.cos(2*np.pi*(yy-shift_xy[1])/20)


class DriftTests(unittest.TestCase):
    def test_subpixel_image_motion_and_alignment_sign(self):
        expected = np.array([2.35, -1.65])
        result = measure_translation(landmarks(), landmarks(shift_xy=expected), max_shift_px=10)
        self.assertTrue(result["accepted"], result["blockers"])
        np.testing.assert_allclose(result["observed_shift_xy"], expected, atol=.05)
        np.testing.assert_allclose(result["move_image_to_reference_shift_yx"], [-expected[1], -expected[0]], atol=.05)
        self.assertTrue(result["quality"]["subpixel_refined"])
        self.assertFalse(result["quality"]["quality_is_probability"])

    def test_gain_offset_and_native_current_magnitude_do_not_change_shift(self):
        reference = landmarks()*1e-11+3e-10
        moving = landmarks(shift_xy=[-3.2, 2.4])*4e-11+7e-10
        result = measure_translation(reference, moving, max_shift_px=10)
        self.assertTrue(result["accepted"], result["blockers"])
        np.testing.assert_allclose(result["observed_shift_xy"], [-3.2, 2.4], atol=.05)

    def test_invalid_fills_are_never_measurements_or_normalization_statistics(self):
        reference, moving = landmarks(), landmarks(shift_xy=[3.1, -2.2])
        rv, mv = np.ones(reference.shape, bool), np.ones(moving.shape, bool)
        rv[8:22, 10:29] = False
        mv[65:90, 80:95] = False
        baseline = measure_translation(reference, moving, rv, mv, max_shift_px=10)
        reference[~rv] = np.nan
        moving[~mv] = 1e30
        source_r, source_m = reference.copy(), moving.copy()
        result = measure_translation(reference, moving, rv, mv, max_shift_px=10)
        self.assertTrue(result["accepted"], result["blockers"])
        np.testing.assert_allclose(result["observed_shift_xy"], [3.1, -2.2], atol=.05)
        np.testing.assert_array_equal(result["observed_shift_xy"], baseline["observed_shift_xy"])
        np.testing.assert_array_equal(reference, source_r)
        np.testing.assert_array_equal(moving, source_m)

    def test_roi_ignores_an_unrelated_bright_feature_outside_it(self):
        reference, moving = landmarks(), landmarks(shift_xy=[2.3, 1.4])
        reference[3:8, 3:8] = 1e15
        moving[116:121, 116:121] = 1e15
        roi = (20, 20, 107, 107)
        result = measure_translation(reference, moving, roi_px=roi, max_shift_px=10)
        self.assertTrue(result["accepted"], result["blockers"])
        self.assertEqual(result["roi_px"], list(roi))
        np.testing.assert_allclose(result["observed_shift_xy"], [2.3, 1.4], atol=.05)

    def test_periodic_aliases_are_rejected_even_outside_the_shift_bound(self):
        result = measure_translation(periodic(), periodic([3, 2]), max_shift_px=6)
        self.assertFalse(result["accepted"])
        self.assertTrue(result["quality"]["repeated_or_periodic_peaks"])
        self.assertGreater(result["quality"]["competing_peak_count"], 1)
        self.assertTrue(any("周期" in text for text in result["blockers"]))

    def test_explicit_prior_can_resolve_an_alias_but_is_reported_as_an_assumption(self):
        result = measure_translation(periodic(), periodic([3, 2]), max_shift_px=24,
                                     prior_shift_xy=[3, 2], prior_radius_px=2)
        self.assertTrue(result["accepted"], result["blockers"])
        self.assertTrue(result["quality"]["repeated_or_periodic_peaks"])
        self.assertTrue(result["quality"]["ambiguity_resolved_by_prior"])
        self.assertEqual(result["prior_shift_xy"], [3., 2.])
        np.testing.assert_allclose(result["observed_shift_xy"], [3, 2], atol=.01)

    def test_excluded_true_peak_cannot_be_reported_as_reliable_motion(self):
        result = measure_translation(landmarks(), landmarks(shift_xy=[10, 0]), max_shift_px=8)
        self.assertFalse(result["accepted"])
        self.assertTrue(result["quality"]["at_constraint_boundary"])
        self.assertTrue(any("边界" in text or "更强" in text for text in result["blockers"]))

    def test_unrelated_frames_do_not_produce_a_trusted_velocity(self):
        reference = gaussian_filter(np.random.default_rng(1).normal(size=(128, 128)), 1.)
        moving = gaussian_filter(np.random.default_rng(8).normal(size=(128, 128)), 1.)
        result = estimate_drift([reference, moving], [0, 10], max_shift_px=15)
        self.assertFalse(result["accepted"])
        self.assertIsNone(result["velocity_px_s"])
        self.assertTrue(result["blockers"])
        self.assertTrue(any("帧 1" in blocker for blocker in result["blockers"]))

    def test_two_frames_only_report_average_velocity_in_real_seconds(self):
        result = estimate_drift([landmarks(), landmarks(shift_xy=[3.2, -2.4])],
                                [100, 108], max_shift_px=10, protocol_ids=["current-trace", "current-trace"])
        self.assertTrue(result["accepted"])
        np.testing.assert_allclose(result["velocity_px_s"], [.4, -.3], atol=.01)
        self.assertEqual(result["time_unit"], "s")
        self.assertEqual(result["pairs"][0]["elapsed_s"], 8)
        self.assertFalse(result["trend"]["cross_validation_available"])
        self.assertIsNone(result["trend"]["constant_velocity_supported"])
        self.assertFalse(result["static_compensation_modified"])
        self.assertFalse(result["physical_write_read_validated"])
        self.assertTrue(result["protocol_verified"])
        self.assertIn("caller-supplied", result["protocol_verification_scope"])
        json.dumps(result, ensure_ascii=False, allow_nan=False)

    def test_four_frames_verify_a_constant_velocity_on_heldout_frames(self):
        times = np.array([100., 104., 111., 119.])
        velocity = np.array([.18, -.12])
        images = [landmarks(shift_xy=(time-times[0])*velocity) for time in times]
        result = estimate_drift(images, times, max_shift_px=10)
        self.assertTrue(result["accepted"])
        np.testing.assert_allclose(result["velocity_px_s"], velocity, atol=.005)
        self.assertTrue(result["trend"]["cross_validation_available"])
        self.assertTrue(result["trend"]["constant_velocity_supported"])
        self.assertEqual(len(result["trend"]["folds"]), 3)
        self.assertLess(result["trend"]["heldout_rmse_px"], .1)

    def test_accelerating_motion_is_measured_but_not_approved_for_constant_velocity_extrapolation(self):
        images = [landmarks(), landmarks(shift_xy=[1, 0]), landmarks(shift_xy=[8, 0])]
        result = estimate_drift(images, [0, 10, 20], max_shift_px=12)
        self.assertTrue(result["accepted"])
        self.assertFalse(result["trend"]["constant_velocity_supported"])
        self.assertGreater(result["trend"]["heldout_rmse_px"], .5)
        self.assertTrue(any("不支持" in text for text in result["warnings"]))

    def test_invalid_times_and_protocols_are_rejected_before_registration(self):
        images = [landmarks(), landmarks()]
        for times in ([0], [0, 0], [10, 0], [0, np.nan], [0, np.inf]):
            with self.subTest(times=times), patch("stm_drift.measure_translation") as registration:
                with self.assertRaises(ValueError):
                    estimate_drift(images, times)
                registration.assert_not_called()
        with self.assertRaisesRegex(ValueError, "协议"):
            estimate_drift(images, [0, 10], protocol_ids=["Current Trace", "Current Retrace"])

    def test_unsupported_shapes_masks_flat_data_and_constraints_are_rejected(self):
        with self.assertRaisesRegex(ValueError, "尺寸"):
            measure_translation(landmarks(), np.ones((96, 128)))
        with self.assertRaisesRegex(ValueError, "掩膜"):
            measure_translation(landmarks(), landmarks(), reference_valid=np.ones((2, 2), bool))
        with self.assertRaisesRegex(ValueError, "强度"):
            measure_translation(np.ones((64, 64)), np.ones((64, 64)))
        with self.assertRaisesRegex(ValueError, "32"):
            measure_translation(np.arange(16).reshape(4, 4), np.arange(16).reshape(4, 4))
        for kwargs in ({"max_shift_px": 0}, {"max_shift_px": np.nan},
                       {"roi_px": (-1, 0, 127, 127)}, {"roi_px": (0, 0, 12.5, 12)},
                       {"prior_shift_xy": [1]}, {"prior_shift_xy": [1, 1], "prior_radius_px": 0}):
            with self.subTest(kwargs=kwargs), self.assertRaises(ValueError):
                measure_translation(landmarks(), landmarks(), **kwargs)


if __name__ == "__main__":
    unittest.main(verbosity=2)
