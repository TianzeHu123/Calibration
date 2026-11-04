"""Check the calibration adapter against independent Gwyddion menu fixtures."""
from copy import deepcopy
import json
from pathlib import Path
import unittest
from unittest.mock import patch

import numpy as np

from stm_calib_processing import prepare_calibration_image, processing_report_for_json
from stm_workbench.gwyddion_processing import _native


def image_data(raw):
    valid = np.isfinite(raw)
    return dict(read_image=raw, analysis_image=np.where(valid, raw, 0.0), valid_mask=valid,
                scan_frame=(0, 0, raw.shape[1] - 1, raw.shape[0] - 1),
                source_shape=raw.shape)


def decode_mask(encoded):
    decoded = np.zeros(np.prod(encoded["shape"]), dtype=bool)
    for start, count in encoded["runs"]:
        decoded[start:start + count] = True
    return decoded.reshape(encoded["shape"])


class CalibrationProcessingValidationTests(unittest.TestCase):
    def test_raw_preserves_original_invalid_samples_and_uses_existing_analysis_copy(self):
        raw = np.arange(35, dtype=float).reshape(5, 7)
        raw[2, 3] = np.nan
        data = image_data(raw)
        original = deepcopy(data)
        with patch("stm_calib_processing.apply_recipe") as processor:
            actual = prepare_calibration_image(data, {})
            processor.assert_not_called()
        np.testing.assert_array_equal(actual["read_image"], original["read_image"])
        np.testing.assert_array_equal(actual["analysis_image"], original["analysis_image"])
        np.testing.assert_array_equal(actual["point_valid_mask"], original["valid_mask"])
        self.assertFalse(np.shares_memory(actual["analysis_image"], data["analysis_image"]))
        self.assertFalse(actual["scar_mask"].any())
        self.assertEqual(actual["scan_frame"], data["scan_frame"])
        self.assertFalse(processing_report_for_json(actual)["xy_resampled"])

    def test_nonfinite_original_is_rejected_before_recipe_or_dll_even_when_analysis_is_filled(self):
        for value in (np.nan, np.inf, -np.inf):
            for method in ("gwyddion_plane", "gwyddion_rows", "gwyddion_scars"):
                raw = np.ones((5, 7))
                raw[2, 3] = value
                with self.subTest(value=value, method=method), patch("stm_calib_processing.apply_recipe") as processor:
                    with self.assertRaisesRegex(ValueError, "缺失像素"):
                        prepare_calibration_image(image_data(raw), {"processing_method": method})
                    processor.assert_not_called()

    def test_unknown_method_and_fractional_integer_settings_are_explicit_errors(self):
        data = image_data(np.ones((5, 7)))
        for values in ({"processing_method": "unknown"},
                       {"processing_method": "gwyddion_rows", "row_degree": "1.5"},
                       {"processing_method": "gwyddion_scars", "scar_min_length": "2.5"}):
            with self.subTest(values=values), self.assertRaises(ValueError):
                prepare_calibration_image(data, values)


class CalibrationProcessingNativeTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        try:
            cls.native = _native()
        except ValueError as error:
            raise unittest.SkipTest(str(error)) from error
        cls.fixture = Path(__file__).parent / "stm_workbench/verification/formats/gwyddion_three_steps_reference.npz"
        if not cls.fixture.is_file():
            raise unittest.SkipTest("Independent Gwyddion menu fixtures are not available")

    def test_all_three_stages_match_independent_synthetic_and_real_mi_menu_outputs(self):
        with np.load(self.fixture) as reference:
            for prefix in ("synthetic", "mi_topography_trace"):
                raw = reference[prefix + "_input"].copy()
                data = image_data(raw)
                originals = {key: data[key].copy() for key in ("read_image", "analysis_image", "valid_mask")}
                tolerance = float(np.max(np.abs(raw))) * 1e-14
                for count, (method, suffix) in enumerate((("gwyddion_plane", "level"),
                    ("gwyddion_rows", "align_rows"), ("gwyddion_scars", "scars_remove")), start=1):
                    with self.subTest(input=prefix, method=method):
                        # Deliberately corrupt the prefilled analysis copy: processing must use original Z data.
                        data["analysis_image"] = np.zeros(raw.shape)
                        actual = prepare_calibration_image(data, {"processing_method": method})
                        np.testing.assert_allclose(actual["analysis_image"], reference[prefix + "_" + suffix],
                                                   rtol=0, atol=tolerance)
                        self.assertEqual(len(actual["processing_report"]["steps"]), count)
                        self.assertEqual(actual["analysis_image"].shape, raw.shape)
                        self.assertEqual(actual["scan_frame"], data["scan_frame"])
                        self.assertEqual(actual["source_shape"], data["source_shape"])
                        self.assertFalse(actual["processing_report"]["xy_resampled"])
                        self.assertFalse(np.shares_memory(actual["analysis_image"], raw))
                        np.testing.assert_array_equal(data["read_image"], originals["read_image"])
                        np.testing.assert_array_equal(data["valid_mask"], originals["valid_mask"])
                        np.testing.assert_array_equal(data["analysis_image"], np.zeros(raw.shape))

    def test_positive_and_negative_repairs_are_excluded_and_masks_roundtrip_as_rle(self):
        raw = np.full((64, 96), 5e-9)
        raw[18, 20:65] += 4e-9
        raw[41:43, 30:80] -= 4e-9
        data = image_data(raw)
        original = deepcopy(data)
        actual = prepare_calibration_image(data, {"processing_method": "gwyddion_scars"})
        self.assertTrue(actual["scar_positive_mask"][18, 30:55].all())
        self.assertTrue(actual["scar_negative_mask"][41:43, 40:70].all())
        np.testing.assert_array_equal(actual["scar_mask"], actual["scar_positive_mask"] | actual["scar_negative_mask"])
        np.testing.assert_array_equal(actual["point_valid_mask"], data["valid_mask"] & ~actual["scar_mask"])
        self.assertFalse(actual["point_valid_mask"][actual["scar_mask"]].any())
        for key in ("read_image", "analysis_image", "valid_mask"):
            np.testing.assert_array_equal(data[key], original[key])
        report = processing_report_for_json(actual)
        self.assertNotIn("noise_input", report)
        self.assertEqual(report["shape"], list(raw.shape))
        self.assertEqual(report["library_version"], self.native.version)
        self.assertTrue(report["source"])
        self.assertEqual(report["recipe"]["row_degree"], 1)
        self.assertEqual(report["recipe"]["scar_positive_iterations"], 1)
        self.assertEqual(report["recipe"]["scar_negative_iterations"], 1)
        self.assertTrue(report["repaired_pixels_excluded_from_local_centroids"])
        for key in ("scar_mask", "scar_positive_mask", "scar_negative_mask"):
            np.testing.assert_array_equal(decode_mask(report[key]), actual[key])
            self.assertEqual(report[key]["pixel_count"], int(actual[key].sum()))
        json.dumps(report, ensure_ascii=False, allow_nan=False)
        self.assertLess(len(json.dumps(report)), 15000)
        self.assertIsInstance(actual["processing_report"]["scar_mask"], np.ndarray)
        self.assertIn("noise_input", actual["processing_report"])


if __name__ == "__main__":
    unittest.main()
