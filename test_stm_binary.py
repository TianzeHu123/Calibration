"""Binary location checks with independently specified foreground geometry."""
import unittest
from unittest.mock import patch

import numpy as np

from stm_binary import binary_detection


class BinaryDetectionTests(unittest.TestCase):
    def test_known_regions_and_isolated_noise(self):
        image = np.zeros((40, 50))
        yy, xx = np.indices(image.shape)
        image[(xx - 12) ** 2 + (yy - 11) ** 2 <= 9] = 8
        image[25:29, 32:36] = 10
        image[6, 40] = 10
        result = binary_detection(image, threshold_percent=70, max_area=40)
        np.testing.assert_allclose(result["points"], [[12, 11], [33.5, 26.5]])
        np.testing.assert_array_equal(result["areas"], [29, 16])
        self.assertEqual(result["report"]["rejected_area"], 1)
        self.assertEqual(result["mask"].dtype, np.bool_)

    def test_two_internal_peaks_are_one_geometric_center(self):
        image = np.zeros((30, 40))
        image[10:15, 12:23] = 8
        image[12, 14] = 15
        image[12, 20] = 25
        result = binary_detection(image, threshold_percent=20)
        np.testing.assert_allclose(result["points"], [[17, 12]])
        np.testing.assert_array_equal(result["areas"], [55])

    def test_dark_features_use_opposite_polarity(self):
        image = np.full((30, 40), 20.)
        image[10:13, 21:25] = 2
        result = binary_detection(image, threshold_percent=25, polarity="dark")
        np.testing.assert_allclose(result["points"], [[22.5, 11]])
        self.assertAlmostEqual(result["report"]["raw_threshold"], 6.5)

    def test_threshold_change_selects_a_different_region(self):
        image = np.zeros((40, 40))
        image[8:11, 9:12] = 4
        image[25:28, 26:29] = 10
        low = binary_detection(image, threshold_percent=30)
        high = binary_detection(image, threshold_percent=70)
        self.assertEqual(len(low["points"]), 2)
        np.testing.assert_allclose(high["points"], [[27, 26]])

    def test_eight_connectivity_joins_diagonals(self):
        image = np.zeros((12, 12))
        image[4, 4] = 1
        image[5, 5] = 1
        result = binary_detection(image, min_area=1)
        np.testing.assert_allclose(result["points"], [[4.5, 4.5]])
        np.testing.assert_array_equal(result["areas"], [2])

    def test_invalid_and_excluded_bright_pixels_do_not_change_measurement(self):
        image = np.zeros((40, 40))
        image[12:15, 12:15] = 10
        valid = np.ones(image.shape, dtype=bool)
        valid[3:7, 3:7] = False
        reference = binary_detection(image, valid, ((25, 25, 29, 29),))
        modified = image.copy()
        modified[3:7, 3:7] = 1e9
        modified[25:30, 25:30] = 1e12
        modified[5, 5] = np.nan
        result = binary_detection(modified, valid, ((25, 25, 29, 29),))
        np.testing.assert_allclose(result["points"], reference["points"])
        np.testing.assert_array_equal(result["mask"], reference["mask"])
        self.assertEqual(result["report"]["normalization_high"], 10)
        self.assertFalse(result["mask"][3:7, 3:7].any())
        self.assertFalse(result["mask"][25:30, 25:30].any())

    def test_boundary_and_one_pixel_invalid_neighbors_are_rejected(self):
        image = np.zeros((30, 30))
        image[0:3, 4:7] = 10
        image[10:13, 10:13] = 10
        image[20:23, 20:23] = 10
        valid = np.ones(image.shape, dtype=bool)
        valid[9, 9] = False
        result = binary_detection(image, valid)
        np.testing.assert_allclose(result["points"], [[21, 21]])
        self.assertEqual(result["report"]["rejected_boundary_invalid"], 2)

    def test_excluded_region_neighbor_is_rejected(self):
        image = np.zeros((24, 24))
        image[8:11, 8:11] = 5
        result = binary_detection(image, exclude_regions_px=((7, 7, 7, 7),))
        self.assertEqual(len(result["points"]), 0)
        self.assertEqual(result["report"]["rejected_boundary_invalid"], 1)

    def test_flat_images_at_threshold_endpoints_have_no_features(self):
        for polarity in ("bright", "dark"):
            for threshold in (0, 100):
                with self.subTest(polarity=polarity, threshold=threshold):
                    result = binary_detection(np.full((12, 12), 3.),
                                              threshold_percent=threshold, polarity=polarity)
                    self.assertFalse(result["mask"].any())
                    self.assertEqual(result["points"].shape, (0, 2))
                    self.assertEqual(result["report"]["normalization"], "constant")

    def test_threshold_endpoints_are_inclusive(self):
        image = np.full((20, 20), 5.)
        image[7:10, 8:11] = 10
        bright = binary_detection(image, threshold_percent=100)
        np.testing.assert_allclose(bright["points"], [[9, 8]])
        dark = binary_detection(-image, threshold_percent=0, polarity="dark")
        np.testing.assert_allclose(dark["points"], [[9, 8]])

    def test_parameters_rejected_before_detection(self):
        for args in ({"threshold_percent": -1}, {"threshold_percent": 101},
                     {"threshold_percent": np.nan}, {"threshold_percent": np.inf},
                     {"threshold_percent": "bad"}, {"polarity": "both"},
                     {"min_area": 0}, {"max_area": -1}, {"min_area": 1.5},
                     {"min_area": True}, {"min_area": 40, "max_area": 20}):
            with self.subTest(args=args), patch("stm_binary.ndi.label") as label:
                with self.assertRaises(ValueError):
                    binary_detection(np.zeros((20, 20)), **args)
                label.assert_not_called()

    def test_invalid_input_has_no_usable_pixels(self):
        for image, mask in ((np.full((5, 5), np.nan), None),
                            (np.zeros((5, 5)), np.zeros((5, 5), dtype=bool))):
            with self.subTest(mask=mask is not None), self.assertRaises(ValueError):
                binary_detection(image, mask)
        with self.assertRaises(ValueError):
            binary_detection(np.zeros((5, 5)), np.ones((6, 5), dtype=bool))
        with self.assertRaises(ValueError):
            binary_detection(np.zeros((5, 5)), exclude_regions_px=((0, 0, 4, 4),))

    def test_input_arrays_remain_unchanged(self):
        image = np.zeros((24, 24))
        image[10:13, 10:13] = 8
        valid = np.ones(image.shape, dtype=bool)
        before_image, before_mask = image.copy(), valid.copy()
        binary_detection(image, valid, ((2, 2, 4, 4),))
        np.testing.assert_array_equal(image, before_image)
        np.testing.assert_array_equal(valid, before_mask)


if __name__ == "__main__":
    unittest.main()
