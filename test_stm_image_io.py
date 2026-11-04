"""Native STM import keeps channel identity, measurements and missing pixels."""
from pathlib import Path
import tempfile
import unittest

import numpy as np
from PIL import Image

from stm_calibration import CalibConfig, detect_points, load_any_image, normalize_img
from stm_image_io import prepare_analysis_image, read_stm_source
from stm_workbench.data_io import gsf_bytes
from stm_workbench.test_data_io import sample_gwy
from stm_workbench.test_mi_reader import sample_mi


class NativeSourceTests(unittest.TestCase):
    def setUp(self):
        self.folder = tempfile.TemporaryDirectory()
        self.addCleanup(self.folder.cleanup)
        self.root = Path(self.folder.name)

    def write(self, name, content):
        path = self.root / name
        path.write_bytes(content)
        return path

    def test_mi_16bit_automatic_height_trace_not_first_current_or_retrace(self):
        data = np.array([[-32768, -1, 0], [1, 16384, 32767]])
        buffers = [("Current", "Trace", "nA", 10, data),
                   ("Topography", "Retrace", "nm", 20, data),
                   ("Topography", "Trace", "nm", 30, data)]
        path = self.write("channels.MI", sample_mi(data, buffers=buffers))
        source = read_stm_source(path)
        self.assertEqual(source["channel_id"], 2)
        self.assertEqual([x["channel_id"] for x in source["channels"]], [0, 1, 2])
        np.testing.assert_allclose(source["data"], data[::-1] * 30e-9 / 32768)
        self.assertEqual(source["data"].dtype, np.float64)
        self.assertEqual((source["dx_nm"], source["dy_nm"]), (1., 2.))
        self.assertEqual(source["z_unit"], "m")
        self.assertIn("正扫", source["selection_reason"])
        selected = read_stm_source(path, "1")
        np.testing.assert_allclose(selected["data"], data[::-1] * 20e-9 / 32768)
        np.testing.assert_array_equal(load_any_image(str(path), "1"), selected["data"])

    def test_mi_32bit_header_sniff_and_no_extra_retrace_mirror(self):
        data = np.array([[-2147483648, 2147483647], [0, 123456]], dtype="<i4")
        raw = sample_mi(data, "BINARY_32", buffers=[("Height", "Retrace", "nm", 9, data)])
        source = read_stm_source(self.write("instrument.raw", raw))
        self.assertEqual(source["source_format"], "MI")
        self.assertEqual(source["metadata"]["source_encoding"], "BINARY_32")
        np.testing.assert_allclose(source["data"], data[::-1] * 9e-9 / 2147483648)
        self.assertIn("首个高度", source["selection_reason"])

    def test_mi_nonheight_fallback_explained_and_unknown_id_rejected(self):
        data = np.arange(6).reshape(2, 3)
        path = self.write("current.mi", sample_mi(data, buffers=[("Current", "Trace", "nA", 10, data)]))
        source = read_stm_source(path)
        self.assertEqual(source["channel_id"], 0)
        self.assertIn("请核对", source["selection_reason"])
        self.assertEqual(source["z_unit"], "A")
        with self.assertRaisesRegex(ValueError, "通道 ID"):
            read_stm_source(path, "10")

    def test_mi_truncated_spectroscopy_and_ascii_rejected(self):
        cases = [("broken.mi", sample_mi()[:-2]),
                 ("spectrum.mi", sample_mi().replace(b"fileType      Image", b"fileType      Spectroscopy")),
                 ("ascii.mi", sample_mi(encoding="ASCII"))]
        for name, raw in cases:
            with self.subTest(name=name), self.assertRaises(ValueError):
                read_stm_source(self.write(name, raw))

    def test_gwy_nonconsecutive_ids_metadata_and_mask_are_preserved(self):
        path = self.write("two.gwy", sample_gwy())
        height = read_stm_source(path)
        self.assertEqual(height["channel_id"], 2)
        self.assertEqual(height["metadata"]["source_metadata"]["Bias"], "0.1 V")
        self.assertEqual([x["channel_id"] for x in height["channels"]], [2, 7])
        current = read_stm_source(path, "7")
        self.assertTrue(np.isnan(current["data"][0, 1]))
        self.assertFalse(current["valid_mask"][0, 1])
        self.assertEqual(current["data"][2, 3], 11)
        self.assertEqual(current["channels"][1]["shape"], (3, 4))
        self.assertAlmostEqual(current["dx_nm"], .25)

    def test_gsf_scale_resolution_and_nan_survive_display_preparation(self):
        data = np.arange(15, dtype=float).reshape(3, 5)
        data[1, 2] = np.nan
        source = read_stm_source(self.write("original.gsf", gsf_bytes(data, .17, .31, "nm")))
        before = source["data"].copy()
        working, valid = prepare_analysis_image(source)
        display = normalize_img(source["data"], valid)
        self.assertTrue(np.isfinite(working).all())
        self.assertFalse(valid[1, 2])
        self.assertEqual(display[1, 2], 0)
        np.testing.assert_array_equal(source["data"], before)
        np.testing.assert_allclose(source["data"], data * 1e-9, rtol=1e-6)
        self.assertAlmostEqual(source["dx_nm"], .17)
        self.assertAlmostEqual(source["dy_nm"], .31)

    def test_npz_named_channels_and_metadata_do_not_assume_first_array(self):
        path = self.root / "channels.npz"
        np.savez(path, dx_nm=.2, dy_nm=.3, z_unit="m", metadata_json='{"Bias":"1 V"}',
                 current=np.ones((3, 4)), height=np.arange(12).reshape(3, 4))
        source = read_stm_source(path)
        self.assertEqual(source["channel_id"], "height")
        self.assertEqual(source["metadata"]["source_metadata"]["Bias"], "1 V")
        self.assertAlmostEqual(source["dx_nm"], .2)
        np.testing.assert_array_equal(read_stm_source(path, "current")["data"], np.ones((3, 4)))

    def test_npz_valid_mask_keeps_source_missing(self):
        path = self.root / "masked.npz"
        valid = np.ones((3, 4), bool)
        valid[1, 1] = False
        np.savez(path, data=np.arange(12).reshape(3, 4), valid_mask=valid)
        source = read_stm_source(path)
        self.assertTrue(np.isnan(source["data"][1, 1]))
        self.assertIsNone(source["dx_nm"])

    def test_raster_luminance_16bit_and_unknown_scale(self):
        rgb = np.zeros((4, 5, 3), np.uint8)
        rgb[1, 2, 1] = 255
        path = self.root / "reference.png"
        Image.fromarray(rgb).save(path)
        source = read_stm_source(path)
        self.assertAlmostEqual(source["data"][1, 2], 255 * .7152)
        self.assertEqual(source["metadata"]["data_kind"], "intensity")
        self.assertIsNone(source["dx_nm"])
        path = self.root / "gray.tiff"
        pixels = np.array([[0, 65535], [1234, 43210]], np.uint16)
        Image.fromarray(pixels).save(path)
        np.testing.assert_array_equal(read_stm_source(path)["data"], pixels)

    def test_multiframe_raster_still_rejected(self):
        path = self.root / "stack.tif"
        frame = Image.fromarray(np.zeros((3, 4), np.uint16))
        frame.save(path, save_all=True, append_images=[frame])
        with self.assertRaisesRegex(ValueError, "多页/多帧"):
            read_stm_source(path)

    def test_unsupported_native_formats_report_scope_without_guessing(self):
        for suffix in ("sxm", "spm", "nid"):
            with self.subTest(suffix=suffix), self.assertRaisesRegex(ValueError, "尚未支持.*原始格式"):
                read_stm_source(self.write("unsupported." + suffix, b"unsupported raw image"))
        with self.assertRaisesRegex(ValueError, "无法识别此 STM 文件格式"):
            read_stm_source(self.write("unknown.bin", b"unrecognized header"))

    def test_masked_measurements_do_not_create_detected_points(self):
        yy, xx = np.mgrid[:80, :90]
        data = (np.exp(-((xx-20.3)**2+(yy-23.1)**2)/(2*1.2**2))
                + np.exp(-((xx-60.2)**2+(yy-51.6)**2)/(2*1.2**2)))
        data[48:55, 58:64] = np.nan
        mask = np.isfinite(data)
        points = detect_points(data, CalibConfig(scan_shape=data.shape, valid_mask=mask))
        self.assertEqual(points.shape, (1, 2))
        np.testing.assert_allclose(points[0], [20.3, 23.1], atol=.1)
        self.assertTrue(np.isnan(data[51, 60]))

    def test_invalid_mask_and_all_invalid_source_rejected(self):
        for source in ({"data": np.full((2, 2), np.nan)},
                       {"data": np.ones((2, 2)), "valid_mask": np.ones((2, 3), bool)},
                       {"data": np.array([[np.nan, 1], [2, 3]]), "valid_mask": np.ones((2, 2), bool)}):
            with self.subTest(source=source), self.assertRaises(ValueError):
                prepare_analysis_image(source)
        with self.assertRaisesRegex(ValueError, "NaN"):
            normalize_img(np.array([[0., 1.], [np.nan, 1.]]))


if __name__ == "__main__":
    unittest.main()
