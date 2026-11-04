"""Desired readback targets must not change an existing calibration fit."""
from copy import deepcopy
from dataclasses import replace
import unittest

import numpy as np

from stm_calibration import evaluate_forward
from stm_nonlinear import set_export_targets
import test_stm_nonlinear as fixtures


class ExportTargetTests(unittest.TestCase):
    def setUp(self):
        self.fixture = fixtures.NonlinearCalibrationTests()
        self.fixture.setUp()
        read = evaluate_forward(self.fixture.model, self.fixture.plan[self.fixture.keep])
        self.result = self.fixture.calibrate(read)
        self.targets = self.fixture.plan[[17, 18, 19, 25, 26, 27]].copy()

    def test_target_change_preserves_fit_and_original_result(self):
        original = self.result
        original_validation = deepcopy(original["validation"])
        original_commands = original["corrected_points"].copy()
        updated = set_export_targets(original, self.targets)
        self.assertIsNot(updated, original)
        self.assertIsNot(updated["validation"], original["validation"])
        self.assertEqual(updated["model_data"], original["model_data"])
        self.assertEqual(updated["validation"]["cross_validation"], original_validation["cross_validation"])
        self.assertEqual(updated["validation"]["spatial_support"], original_validation["spatial_support"])
        for key in ("plan_points", "plan_center", "read_center", "matched_plan_indices",
                    "matched_read_indices", "inlier_plan_indices", "inlier_read_indices"):
            np.testing.assert_array_equal(updated[key], original[key])
        for key in ("rmse_px", "match_fraction", "inliers", "n_plan", "selected_model"):
            self.assertEqual(updated[key], original[key])
        self.assertEqual(original["validation"], original_validation)
        np.testing.assert_array_equal(original["corrected_points"], original_commands)
        np.testing.assert_array_equal(original["target_points"], original["plan_points"])
        self.targets[0] += 1
        self.assertFalse(np.array_equal(updated["target_points"], self.targets))

    def test_unreachable_target_does_not_permanently_block_reachable_target(self):
        unreachable = set_export_targets(self.result, self.fixture.plan + [400, 0])
        self.assertFalse(unreachable["export_allowed"])
        self.assertTrue(unreachable["validation"]["target_inverse_blockers"])
        self.assertEqual(unreachable["validation"]["model_blockers"], [])
        reachable = set_export_targets(unreachable, self.targets)
        self.assertEqual(reachable["validation"]["target_inverse_blockers"], [])
        self.assertTrue(reachable["export_allowed"], reachable["export_blockers"])
        np.testing.assert_allclose(evaluate_forward(reachable["model_data"], reachable["corrected_points"]),
                                   self.targets, atol=1e-4)
        self.assertTrue(unreachable["validation"]["target_inverse_blockers"])

    def test_target_count_is_independent_of_calibration_point_count(self):
        updated = set_export_targets(self.result, self.targets)
        self.assertEqual(updated["plan_points"].shape, (64, 2))
        self.assertEqual(updated["n_plan"], 64)
        self.assertEqual(updated["target_points"].shape, (6, 2))
        self.assertEqual(updated["corrected_points"].shape, (6, 2))
        self.assertTrue(updated["export_allowed"], updated["export_blockers"])
        np.testing.assert_allclose(evaluate_forward(updated["model_data"], updated["corrected_points"]),
                                   self.targets, atol=1e-4)

    def test_invalid_or_duplicate_targets_are_rejected(self):
        for target in ([], [1, 2], [[1, 2, 3]], [[np.nan, 2]], [[1, np.inf]], [[1, 2], [1, 2]]):
            with self.subTest(target=target):
                with self.assertRaises(ValueError):
                    set_export_targets(self.result, target)

    def test_target_change_cannot_clear_failed_model_validation(self):
        forced = replace(self.fixture.cfg, distortion_type="quadratic")
        result = self.fixture.calibrate(self.fixture.plan[self.fixture.keep], forced)
        blockers = result["validation"]["model_blockers"]
        self.assertTrue(any("空间留出验证" in blocker for blocker in blockers))
        updated = set_export_targets(result, self.targets)
        self.assertEqual(updated["validation"]["model_blockers"], blockers)
        self.assertFalse(updated["export_allowed"])
        self.assertTrue(all(blocker in updated["export_blockers"] for blocker in blockers))


if __name__ == "__main__":
    unittest.main()
