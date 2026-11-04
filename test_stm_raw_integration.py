"""Native STM import through the PicoLITH input and masked fitting workflow.

All calibration data here are synthetic; real-file import is checked separately.
"""
from pathlib import Path
import tempfile
import unittest

import numpy as np

from STM_PICOLITH_Calibration_Exe_GUI import (
    MODELS, calibration_report, prepare_inputs, prepare_stm_image,
)
from stm_calibration import calibrate_once, detect_points, normalize_img
from stm_image_io import read_stm_source
from test_stm_calibration import render_gaussians
from test_stm_picolith import ARRAY, COLORS


def input_values(image, pattern, **updates):
    values = dict(read_path=str(image), plan_path=str(pattern), reference_path="",
                  model=next(label for label, kind in MODELS.items() if kind == "translation"),
                  anchor="首点", row_axis="Row 沿 Y", mode="PicoLITH 文件",
                  coordinate_mode="共用 512×512 画布（默认）", min_matches="3",
                  match_radius="6", scan_frame=None, exclude_regions_px=(), channel="auto")
    values.update(updates)
    return values


class RawIntegrationTests(unittest.TestCase):
    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory()
        self.addCleanup(self.temporary.cleanup)
        self.directory = Path(self.temporary.name)
        self.xml = self.directory / "synthetic_template.xml"
        self.xml.write_text("<LithographyExperiment><Primitives>" + ARRAY +
                            "</Primitives>" + COLORS + "</LithographyExperiment>", encoding="utf-8")
        self.source = self.directory / "测量数值.npz"

    def save(self, array, mask=None, dx=.42, dy=.73):
        fields = dict(data=array, dx_nm=dx, dy_nm=dy, z_unit="m", title="Topography")
        if mask is not None:
            fields["valid_mask"] = mask
        np.savez(self.source, **fields)

    def test_source_only_import_does_not_require_xml_or_dimensions(self):
        image = np.arange(72, dtype=float).reshape(8, 9) * 1e-12
        self.save(image)
        before = self.source.read_bytes()
        data = prepare_stm_image(dict(read_path=str(self.source)))
        np.testing.assert_array_equal(data["read_image"], image)
        self.assertEqual(data["source_shape"], (8, 9))
        self.assertEqual(data["scan_frame"], (0, 0, 8, 7))
        self.assertEqual(data["stm_source"]["z_unit"], "m")
        self.assertEqual(self.source.read_bytes(), before)

    def test_physical_metadata_does_not_replace_shared_endpoint_mapping(self):
        image = np.arange(45 * 67, dtype=float).reshape(45, 67) * 1e-12
        mask = np.ones(image.shape, dtype=bool)
        mask[10:13, 20:25] = False
        self.save(image, mask)
        frame = (7, 5, 60, 40)
        data = prepare_inputs(input_values(self.source, self.xml, scan_frame=frame))
        crop = np.s_[5:41, 7:61]
        expected_mask = mask[crop]
        self.assertEqual(data["read_image"].shape, (36, 54))
        np.testing.assert_array_equal(data["cfg"].valid_mask, expected_mask)
        np.testing.assert_array_equal(data["valid_mask"], expected_mask)
        np.testing.assert_array_equal(data["read_image"][expected_mask], image[crop][expected_mask])
        np.testing.assert_array_equal(data["analysis_image"][expected_mask], image[crop][expected_mask])
        self.assertTrue(np.isfinite(data["analysis_image"]).all())
        self.assertTrue(np.isnan(data["read_image"][~expected_mask]).all())
        np.testing.assert_array_equal(data["mapping"].to_pixels([[0, 0], [511, 511]]),
                                      [[0, 0], [53, 35]])
        np.testing.assert_allclose(data["mapping"].to_native(data["plan_px"]),
                                   data["pattern"].points, atol=1e-12)
        self.assertIsNone(data["mapping"].nm_per_pixel)
        self.assertIsNone(data["mapping"].nm_per_native)
        self.save(image, mask, dx=4.2, dy=7.3)
        different_scale = prepare_inputs(input_values(self.source, self.xml, scan_frame=frame))
        np.testing.assert_array_equal(different_scale["plan_px"], data["plan_px"])
        np.testing.assert_array_equal(different_scale["cfg"].valid_mask, expected_mask)

    def test_explicit_mi_channel_reaches_gui_without_an_extra_orientation_flip(self):
        shape = (12, 17)
        values = np.arange(np.prod(shape), dtype=np.int16).reshape(shape)
        buffers = [("Current", "Trace", "nA", values + 1000),
                   ("Topography", "Retrace", "nm", values + 2000),
                   ("Topography", "Trace", "nm", values + 3000)]
        lines = [("fileType", "Image"), ("xPixels", shape[1]), ("yPixels", shape[0]),
                 ("xLength", 85e-9), ("yLength", 24e-9), ("scanUp", "TRUE")]
        for title, direction, unit, _ in buffers:
            lines.extend([("bufferLabel", title), ("direction", direction),
                          ("bufferUnit", unit), ("bufferRange", 32768)])
        lines.append(("data", "BINARY"))
        raw = "".join(f"{key:14s}{value}\n" for key, value in lines).encode("ascii")
        raw += b"".join(array.astype("<i2").tobytes() for _, _, _, array in buffers)
        path = self.directory / "nondefault_trace.mi"
        path.write_bytes(raw)
        auto = prepare_inputs(input_values(path, self.xml))
        self.assertEqual(auto["stm_source"]["channel_id"], 2)
        np.testing.assert_allclose(auto["read_image"], (values + 3000)[::-1] * 1e-9, atol=0)
        retrace = prepare_inputs(input_values(path, self.xml, channel="1"))
        np.testing.assert_allclose(retrace["read_image"], (values + 2000)[::-1] * 1e-9, atol=0)
        current = prepare_inputs(input_values(path, self.xml, channel="0"))
        self.assertEqual(current["stm_source"]["z_unit"], "A")
        np.testing.assert_allclose(current["read_image"], (values + 1000)[::-1] * 1e-9, atol=0)
        np.testing.assert_array_equal(auto["plan_px"], retrace["plan_px"])
        self.assertAlmostEqual(auto["stm_source"]["dx_nm"], 5)
        self.assertAlmostEqual(auto["stm_source"]["dy_nm"], 2)
        self.assertEqual(path.read_bytes(), raw)

    def test_masked_raw_dots_do_not_become_observations_or_move_valid_measurements(self):
        shape = (257, 321)
        self.save(np.zeros(shape))
        preview = prepare_inputs(input_values(self.source, self.xml))
        plan = preview["plan_px"]
        shift = np.array([1.8, -1.2])
        read_points = plan + shift
        signal = 6e-9 + 2e-10 * render_gaussians(read_points, shape=shape)
        signal += 1e-6 * render_gaussians(np.array([[25, 25]]), shape=shape)
        valid = np.ones(shape, dtype=bool)
        missing = [0, 1, 8, 9]
        for x, y in read_points[missing]:
            ix, iy = int(round(x)), int(round(y))
            valid[iy-8:iy+9, ix-8:ix+9] = False
        valid[12:39, 12:39] = False
        self.save(signal, valid)
        original_file = self.source.read_bytes()
        source = read_stm_source(self.source)
        raw_before = source["data"].copy()
        data = prepare_inputs(input_values(self.source, self.xml,
                                          read_center_px=tuple(plan.mean(axis=0) + shift)))
        detected = detect_points(data["read_image"], data["cfg"])
        self.assertEqual(len(detected), 60)
        self.assertGreater(np.min(np.linalg.norm(detected - [25, 25], axis=1)), 20)
        normalize_img(data["read_image"], valid_mask=data["valid_mask"])
        np.testing.assert_array_equal(detect_points(data["read_image"], data["cfg"]), detected)
        data["fit"] = calibrate_once(data["plan_px"], data["read_image"], data["cfg"])
        result = data["fit"]
        self.assertEqual(result["inliers"], 60)
        np.testing.assert_array_equal(np.sort(result["missing_plan_indices"]), missing)
        np.testing.assert_allclose(result["t"], shift, atol=.08)
        np.testing.assert_allclose(result["corrected_points"] + shift, plan, atol=.08)
        np.testing.assert_array_equal(data["analysis_image"][valid], signal[valid])
        np.testing.assert_array_equal(data["read_image"], raw_before)
        np.testing.assert_array_equal(source["data"], raw_before)
        report = calibration_report(data)
        self.assertFalse(report["physical_write_read_validated"])
        self.assertFalse(report["stm_source"]["physical_scale_used_for_shared_canvas"])
        np.testing.assert_allclose(report["stm_source"]["nominal_extent_nm"], [.42 * 321, .73 * 257])
        restored = np.zeros(signal.size, dtype=bool)
        for start, length in report["stm_source"]["invalid_mask"]["runs"]:
            restored[start:start+length] = True
        np.testing.assert_array_equal(restored.reshape(shape), ~valid)
        self.assertEqual(self.source.read_bytes(), original_file)


if __name__ == "__main__":
    unittest.main()
