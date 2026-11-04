"""Independent image/coordinate/export checks for the 2-D PicoLITH workflow.

These are synthetic readbacks, not evidence of a successful physical write.
"""
import json
from pathlib import Path
import tempfile
import unittest
import xml.etree.ElementTree as ET

import numpy as np
from PIL import Image

from STM_PICOLITH_Calibration_Exe_GUI import MODELS, calibration_report, prepare_inputs
from stm_calibration import CalibConfig, assess_export, calibrate_once, detect_points, evaluate_forward
from stm_picolith import load_picolith, write_picolith
from test_stm_calibration import render_gaussians
from test_stm_picolith import ARRAY, COLORS


class Integration2DTests(unittest.TestCase):
    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory()
        self.addCleanup(self.temporary.cleanup)
        self.directory = Path(self.temporary.name)
        self.xml = self.directory / "原始模板.xml"
        self.xml.write_text(
            "<?xml version='1.0'?><LithographyExperiment revision='integration'>"
            "<Primitives>" + ARRAY + "</Primitives>" + COLORS +
            "<Note>preserve this metadata</Note></LithographyExperiment>", encoding="utf-8")
        self.frame = (19, 13, 339, 269)
        self.source_shape = (289, 369)
        self.local_shape = (257, 321)
        self.raster = self.directory / "含边框读回.tiff"
        self.original_xml = self.xml.read_bytes()
        self.model_label = next(label for label, kind in MODELS.items() if kind == "auto")

    def values(self, **updates):
        values = dict(read_path=str(self.raster), plan_path=str(self.xml), reference_path="",
                      model=self.model_label, anchor="首点", row_axis="Row 沿 Y",
                      mode="PicoLITH 文件", coordinate_mode="共用 512×512 画布（默认）",
                      min_matches="3", match_radius="6", scan_frame=self.frame,
                      exclude_regions_px=())
        values.update(updates)
        return values

    def image(self, local):
        source = np.full(self.source_shape, 65535, dtype=np.uint16)
        x0, y0, x1, y1 = self.frame
        source[y0:y1+1, x0:x1+1] = np.round(np.clip(local, 0, 1)*50000).astype(np.uint16)
        Image.fromarray(source).save(self.raster)

    def calibration(self, keep=None, nonlinear=True):
        self.image(np.zeros(self.local_shape))
        preview = prepare_inputs(self.values())
        plan = preview["plan_px"]
        cp = plan.mean(axis=0)
        cr = cp + [0.8, -0.65]
        A = np.array([[1.018, 0.012], [-0.009, 0.986]])
        scale = np.max(np.abs(plan-cp), axis=0)
        B = np.array([[1.9, -0.65, 0.55], [-0.7, 0.8, 1.2]]) if nonlinear else np.zeros((2, 3))

        def physical_map(points):
            uv = (points-cp)/scale
            polynomial = np.column_stack((uv[:, 0]**2, uv[:, 0]*uv[:, 1], uv[:, 1]**2))
            return (points-cp)@A.T + cr + polynomial@B.T

        selected = np.arange(len(plan)) if keep is None else np.asarray(keep)
        dots = physical_map(plan[selected])
        self.image(render_gaussians(dots, shape=self.local_shape))
        data = prepare_inputs(self.values(read_center_px=tuple(cr)))
        data["fit"] = calibrate_once(data["plan_px"], data["read_image"], data["cfg"])
        return data, physical_map

    def test_frame_maps_complete_512_canvas_to_local_pixel_centres(self):
        local = np.arange(np.prod(self.local_shape), dtype=float).reshape(self.local_shape)
        self.image(local/local.max())
        data = prepare_inputs(self.values())
        self.assertEqual(data["read_image"].shape, self.local_shape)
        self.assertEqual(data["source_shape"], self.source_shape)
        np.testing.assert_array_equal(data["mapping"].to_pixels([[0, 0], [511, 511]]),
                                      [[0, 0], [320, 256]])
        np.testing.assert_allclose(data["mapping"].to_native(data["plan_px"]),
                                   data["pattern"].points, atol=1e-12)
        native_centre = data["mapping"].to_native(data["plan_center"])
        np.testing.assert_allclose(native_centre, [243, 244], atol=1e-12)
        self.assertLess(float(data["read_image"].max()), 65535)

    def test_nonlinear_report_json_and_integer_xml_reopen_preserve_mapping(self):
        data, physical_map = self.calibration()
        result = data["fit"]
        self.assertEqual(result["selected_model"], "quadratic")
        self.assertLess(np.max(np.linalg.norm(physical_map(result["corrected_points"])-data["plan_px"], axis=1)), .15)
        native = np.rint(data["mapping"].to_native(result["corrected_points"]))
        commands = data["mapping"].to_pixels(native)
        check = assess_export(result, commands, data["mapping"].pixels_per_native)
        self.assertTrue(check["allowed"], check["blockers"])
        target_error = np.linalg.norm(evaluate_forward(result["model_data"], commands)-data["plan_px"], axis=1)
        self.assertAlmostEqual(check["roundtrip_max_px"], float(target_error.max()))
        output = self.directory / "补偿.xml"
        write_picolith(data["pattern"], native, output, color_indices=data["colors"])
        report_path = self.directory / "补偿.calibration.json"
        report_path.write_text(json.dumps(calibration_report(data, check, native, "integer"),
                                          ensure_ascii=False, allow_nan=False), encoding="utf-8")
        reopened = load_picolith(output)
        report = json.loads(report_path.read_text(encoding="utf-8"))
        np.testing.assert_array_equal(reopened.points, native)
        self.assertEqual(reopened.color_indices, data["colors"])
        np.testing.assert_allclose(evaluate_forward(report["model_data"], commands),
                                   evaluate_forward(result["model_data"], commands), atol=1e-12)
        self.assertEqual(report["coordinates"]["scan_frame_inclusive"], list(self.frame))
        self.assertEqual(report["coordinates"]["source_shape"], list(self.source_shape))
        self.assertFalse(report["physical_write_read_validated"])
        self.assertEqual(ET.tostring(reopened.tree.getroot().find("Colors")),
                         ET.tostring(data["pattern"].tree.getroot().find("Colors")))
        self.assertEqual(reopened.tree.getroot().findtext("Note"), "preserve this metadata")
        self.assertEqual(reopened.tree.getroot().attrib["revision"], "integration")
        self.assertEqual(self.xml.read_bytes(), self.original_xml)

    def test_26_dispersed_matches_remain_distinct_from_26_clustered_matches(self):
        dispersed = [0, 3, 7, 9, 12, 14, 16, 18, 21, 23, 25, 28, 30,
                     32, 35, 39, 41, 44, 46, 48, 51, 54, 56, 58, 61, 63]
        data, _ = self.calibration(dispersed, nonlinear=False)
        result = data["fit"]
        self.assertEqual(result["inliers"], 26)
        np.testing.assert_array_equal(np.sort(result["inlier_plan_indices"]), dispersed)
        self.assertTrue(result["validation"]["spatial_support"]["spread_ok"])
        self.assertTrue(result["export_allowed"], result["export_blockers"])
        self.assertEqual(result["corrected_points"].shape, (64, 2))
        clustered, _ = self.calibration(np.arange(26), nonlinear=False)
        clustered_result = clustered["fit"]
        self.assertEqual(clustered_result["inliers"], 26)
        self.assertFalse(clustered_result["validation"]["spatial_support"]["spread_ok"])
        self.assertFalse(clustered_result["export_allowed"])
        self.assertTrue(any("空间分布" in message for message in clustered_result["export_blockers"]))

    def test_export_checks_actual_rounded_commands_and_rejects_bad_commands(self):
        data, _ = self.calibration(nonlinear=False)
        result = data["fit"]
        native = np.rint(data["mapping"].to_native(result["corrected_points"]))
        commands = data["mapping"].to_pixels(native)
        baseline = assess_export(result, commands, data["mapping"].pixels_per_native)
        self.assertTrue(baseline["allowed"], baseline["blockers"])
        duplicate = commands.copy()
        duplicate[1] = duplicate[0]
        self.assertTrue(any("重复" in message for message in assess_export(result, duplicate)["blockers"]))
        outside = commands.copy()
        outside[0, 0] = -.5
        self.assertTrue(any("范围" in message for message in assess_export(result, outside)["blockers"]))
        inaccurate = commands.copy()
        inaccurate[15] += [3, -2]
        assessment = assess_export(result, inaccurate)
        self.assertFalse(assessment["allowed"])
        self.assertGreater(assessment["roundtrip_max_px"], 3)

    def test_excluded_bright_annotation_cannot_suppress_real_spots(self):
        shape = (160, 160)
        dots = np.array([[60, 60], [90, 60], [120, 60], [60, 90], [90, 90], [120, 90]], dtype=float)
        baseline = render_gaussians(dots, shape=shape)
        annotated = baseline + 100*render_gaussians(np.array([[20, 20]]), shape=shape)
        original = annotated.copy()
        config = CalibConfig(scan_shape=shape, exclude_regions_px=((10, 10, 30, 30),))
        found = detect_points(annotated, config)
        self.assertEqual(len(found), len(dots))
        distances = np.linalg.norm(found[:, None]-dots[None, :], axis=2)
        self.assertLess(float(distances.min(axis=0).max()), .1)
        np.testing.assert_array_equal(annotated, original)

    def test_exclusion_regions_do_not_rescale_plan_or_move_chosen_center(self):
        data, _ = self.calibration(nonlinear=False)
        values = self.values(read_center_px=tuple(data["read_center"]),
                             exclude_regions_px=((1, 1, 30, 20),))
        masked = prepare_inputs(values)
        np.testing.assert_array_equal(masked["read_image"], data["read_image"])
        np.testing.assert_array_equal(masked["plan_px"], data["plan_px"])
        np.testing.assert_array_equal(masked["read_center"], data["read_center"])
        self.assertEqual(masked["cfg"].exclude_regions_px, ((1, 1, 30, 20),))
        self.assertEqual(masked["scan_frame"], self.frame)


if __name__ == "__main__":
    unittest.main()
