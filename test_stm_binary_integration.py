"""Check binary candidates in the existing fixed-center calibration workflow."""
import unittest

import numpy as np

from stm_calibration import CalibConfig, calibrate_once, detect_points
from STM_PICOLITH_Calibration_Exe_GUI import detection_values


class BinaryIntegrationTests(unittest.TestCase):
    def test_missing_binary_regions_keep_known_translation_and_center(self):
        xx, yy = np.meshgrid([20, 40, 60, 80], [20, 40, 60, 80])
        plan = np.column_stack((xx.ravel(), yy.ravel()))
        shift = np.array([3, -4])
        retained = np.array([0, 2, 3, 4, 6, 7, 8, 10, 11, 13, 15])
        image = np.zeros((110, 110))
        for x, y in plan[retained] + shift:
            image[y-1:y+2, x-1:x+2] = 10
            image[y, x] = 30  # Internal intensity does not move the region center.
        cfg = CalibConfig(scan_shape=image.shape, distortion_type="translation",
                          plan_center_px=(50, 50), read_center_px=(53, 46),
                          detection_method="binary", binary_threshold=20,
                          binary_min_area=5, binary_max_area=20,
                          ransac_residual=.5, nearest_match_maxdist=2,
                          min_matches=3, min_match_fraction=.4)
        result = calibrate_once(plan, image, cfg)
        self.assertEqual(result["inliers"], len(retained))
        self.assertAlmostEqual(result["rmse_px"], 0)
        np.testing.assert_allclose(result["t"], shift)
        np.testing.assert_allclose(result["read_center"], [53, 46])
        np.testing.assert_allclose(result["corrected_points"] + shift, plan)
        self.assertTrue(result["center_locked"])

    def test_config_passes_validity_and_exclusions_to_region_detection(self):
        image = np.zeros((40, 40))
        image[8:11, 8:11] = image[25:28, 25:28] = 10
        valid = np.ones(image.shape, dtype=bool)
        valid[7, 8] = False
        cfg = CalibConfig(detection_method="binary", binary_min_area=5,
                          valid_mask=valid)
        np.testing.assert_allclose(detect_points(image, cfg), [[26, 26]])
        cfg.exclude_regions_px = ((24, 24, 28, 28),)
        self.assertEqual(detect_points(image, cfg).shape, (0, 2))

    def test_inactive_binary_entries_do_not_block_peak_mode(self):
        self.assertEqual(detection_values({"detection_method": "亮峰定位（原方法）",
                                          "binary_threshold": "",
                                          "binary_min_area": "abc"}),
                         {"detection_method": "peaks"})

    def test_active_binary_entries_are_checked(self):
        with self.assertRaisesRegex(ValueError, "阈值"):
            detection_values({"detection_method": "二值区域中心（可调阈值）",
                              "binary_threshold": "101"})


if __name__ == "__main__":
    unittest.main()
