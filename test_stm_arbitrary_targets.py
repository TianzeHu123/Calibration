"""Arbitrary targets tested against independent synthetic command/read truth.

These checks validate file conversion and numerical behavior, not STM writes.
"""
from copy import deepcopy
from dataclasses import replace
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch
import xml.etree.ElementTree as ET

import numpy as np

from stm_calibration import CalibConfig, calibrate_once
from stm_nonlinear import assess_export, set_export_targets
from stm_picolith import load_picolith, write_picolith


SHAPE = (512, 512)
CP = np.array([240., 240.])
CR = np.array([246., 236.])
A = np.array([[1.02, .025], [-.015, .99]])
B = np.array([[3., 2., -1.], [-1., 1.5, 3.]])
COMMANDS = np.array([[280., 180.], [176.5, 300.25], [328., 272.],
                     [226., 151.], [304.75, 324.5], [145., 207.25],
                     [242.125, 258.5]])
COLORS = ('<Colors><Color id="1"><Operation name="Bias">Specified 3.75</Operation>'
          '<Operation name="Pause Time">Specified 0.25</Operation></Color>'
          '<Color id="2"><Operation name="Bias">Specified -1.25</Operation>'
          '<Operation name="Pause Time">Specified 0.5</Operation></Color></Colors>')


def forward_truth(commands, quadratic=False):
    """Independent formula; no calls to the application's forward evaluator."""
    commands = np.asarray(commands, dtype=float)
    centered = commands - CP
    read = centered @ A.T + CR
    if quadratic:
        u, v = centered[:, 0] / 140., centered[:, 1] / 140.
        read[:, 0] += 3*u*u + 2*u*v - v*v
        read[:, 1] += -u*u + 1.5*u*v + 3*v*v
    return read


def point_xml(points, colors):
    primitives = "".join('<Point><PointX>{:.15g}</PointX><PointY>{:.15g}</PointY>'
                         '<ColorIndex>{}</ColorIndex></Point>'.format(x, y, color)
                         for (x, y), color in zip(points, colors))
    return ('<LithographyExperiment revision="arbitrary-target"><Primitives>' + primitives +
            '</Primitives>' + COLORS + '<Note>ordered irregular target</Note></LithographyExperiment>')


class ArbitraryTargetTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        xx, yy = np.meshgrid(np.linspace(100, 380, 8), np.linspace(100, 380, 8))
        cls.plan = np.column_stack((xx.ravel(), yy.ravel()))
        cls.cfg = CalibConfig(scan_shape=SHAPE, distortion_type="auto",
                              plan_center_px=tuple(CP), read_center_px=tuple(CR),
                              min_matches=3, min_match_fraction=.4,
                              nearest_match_maxdist=12, ransac_residual=.7,
                              ransac_trials=200)
        cls.results = {}
        for kind in ("affine", "quadratic"):
            measured = forward_truth(cls.plan, quadratic=kind == "quadratic")
            with patch("stm_calibration.detect_points", return_value=measured):
                result = calibrate_once(cls.plan, np.zeros(SHAPE), cls.cfg)
            cls.results[kind] = result
            if result["selected_model"] != kind or not result["export_allowed"]:
                raise AssertionError((kind, result["selected_model"], result["export_blockers"]))

    def unchanged_calibration(self, actual, before):
        self.assertEqual(actual["model_data"], before["model_data"])
        for key in ("plan_points", "read_points", "plan_center", "read_center",
                    "matched_plan_indices", "matched_read_indices",
                    "inlier_plan_indices", "inlier_read_indices"):
            np.testing.assert_array_equal(actual[key], before[key])
        for key in ("rmse_px", "inliers", "n_plan", "n_read", "match_fraction", "selected_model"):
            self.assertEqual(actual[key], before[key])
        for key in ("cross_validation", "spatial_support", "model_blockers"):
            self.assertEqual(actual["validation"][key], before["validation"][key])

    def test_one_two_and_irregular_targets_match_independent_inverse_truth(self):
        for kind, original in self.results.items():
            before = deepcopy(original)
            result = original
            for commands in (COMMANDS[[4]], COMMANDS[[5, 1]], COMMANDS):
                with self.subTest(kind=kind, count=len(commands)):
                    target = forward_truth(commands, quadratic=kind == "quadratic")
                    # Patching the fit entry also records that target changes
                    # use an existing model, even for one target point.
                    with patch("stm_calibration.calibrate_once", side_effect=AssertionError("refitted target")):
                        result = set_export_targets(result, target)
                    self.assertTrue(result["export_allowed"], result["export_blockers"])
                    self.assertEqual(result["n_plan"], 64)
                    self.assertEqual(result["target_points"].shape, (len(commands), 2))
                    np.testing.assert_array_equal(result["target_points"], target)
                    np.testing.assert_allclose(result["corrected_points"], commands,
                                               atol=.03 if kind == "quadratic" else 1e-9)
                    self.unchanged_calibration(result, before)
            self.unchanged_calibration(original, before)
            np.testing.assert_array_equal(original["target_points"], before["target_points"])
            np.testing.assert_array_equal(original["corrected_points"], before["corrected_points"])

    def test_xml_export_preserves_target_order_colors_and_operations(self):
        colors = [1, 0, 1, 1, 0, 0, 1]
        with tempfile.TemporaryDirectory() as temporary:
            folder = Path(temporary)
            for kind, original in self.results.items():
                for count in (1, 2, 7):
                    with self.subTest(kind=kind, count=count):
                        source = folder / f"target_{kind}_{count}.xml"
                        targets = forward_truth(COMMANDS[:count], kind == "quadratic")
                        source.write_text(point_xml(targets, colors[:count]), encoding="utf-8")
                        original_bytes = source.read_bytes()
                        template = load_picolith(source)
                        updated = set_export_targets(original, template.points)
                        destination = folder / f"corrected_{kind}_{count}.xml"
                        write_picolith(template, updated["corrected_points"], destination,
                                       color_indices=template.color_indices)
                        reopened = load_picolith(destination)
                        np.testing.assert_allclose(reopened.points, updated["corrected_points"], atol=1e-12)
                        self.assertEqual(reopened.color_indices, colors[:count])
                        self.assertEqual(ET.tostring(reopened.tree.getroot().find("Colors")),
                                         ET.tostring(template.tree.getroot().find("Colors")))
                        self.assertEqual(reopened.tree.getroot().attrib, template.tree.getroot().attrib)
                        self.assertEqual(reopened.tree.getroot().findtext("Note"), "ordered irregular target")
                        self.assertEqual(source.read_bytes(), original_bytes)

    def test_quantized_irregular_target_remains_checked_against_its_own_count(self):
        for kind, original in self.results.items():
            with self.subTest(kind=kind):
                target = forward_truth(COMMANDS, kind == "quadratic")
                result = set_export_targets(original, target)
                rounded = np.rint(result["corrected_points"])
                check = assess_export(result, rounded, quantization_step_px=[1, 1])
                self.assertTrue(check["allowed"], check["blockers"])
                errors = np.linalg.norm(forward_truth(rounded, kind == "quadratic") - target, axis=1)
                self.assertLess(errors.max(), check["quantized_roundtrip_tolerance_px"] + .03)
                bad = np.vstack((rounded, [[250, 250]]))
                self.assertFalse(assess_export(result, bad)["allowed"])

    def test_duplicate_target_and_quantization_collision_are_blocked(self):
        original = self.results["affine"]
        with self.assertRaisesRegex(ValueError, "重复"):
            set_export_targets(original, [[240, 240], [240, 240]])
        nearby = np.array([[240.1, 240.1], [240.4, 240.4]])
        result = set_export_targets(original, forward_truth(nearby))
        self.assertTrue(result["export_allowed"])
        check = assess_export(result, np.rint(result["corrected_points"]), quantization_step_px=[1, 1])
        self.assertFalse(check["allowed"])
        self.assertTrue(any("重复" in item for item in check["blockers"]))

    def test_unreachable_target_blocks_export_and_reachable_replacement_recovers(self):
        for kind, original in self.results.items():
            with self.subTest(kind=kind):
                unreachable = set_export_targets(original, forward_truth([[700, 190]], kind == "quadratic"))
                self.assertFalse(unreachable["export_allowed"])
                self.assertTrue(any("范围" in b or "求逆" in b for b in unreachable["export_blockers"]))
                recovered = set_export_targets(unreachable, forward_truth(COMMANDS[[2]], kind == "quadratic"))
                self.assertTrue(recovered["export_allowed"], recovered["export_blockers"])
                self.unchanged_calibration(recovered, original)
                self.assertFalse(unreachable["export_allowed"])

    def test_quadratic_target_outside_observed_support_is_blocked(self):
        original = self.results["quadratic"]
        # Both desired read coordinate and command are inside the 512 canvas,
        # but the command lies outside the calibration hull plus its margin.
        target = forward_truth([[430, 420]], quadratic=True)
        self.assertTrue(np.all((target >= 0) & (target <= 511)))
        result = set_export_targets(original, target)
        self.assertTrue(np.all((result["corrected_points"] >= 0) & (result["corrected_points"] <= 511)))
        self.assertFalse(result["export_allowed"])
        self.assertEqual(result["validation"]["export_assessment"]["outside_support_count"], 1)
        self.assertTrue(any("凸包" in b for b in result["export_blockers"]))

    def test_target_xml_outside_readback_canvas_is_rejected_before_inverse(self):
        # Command reachability and desired readback canvas are separate checks.
        # The application import layer applies the latter before the inverse.
        from STM_PICOLITH_Calibration_Exe_GUI import CoordinateMap, prepare_target
        mapping = CoordinateMap(np.ones(2), np.zeros(2), 1.)
        with tempfile.TemporaryDirectory() as temporary:
            folder = Path(temporary)
            template_path = folder / "calibration_template.xml"
            template_path.write_text(point_xml([[240, 240]], [0]), encoding="utf-8")
            template = load_picolith(template_path)
            for xy in ([-1, 260], [250, 512]):
                with self.subTest(target=xy):
                    target_path = folder / "outside_target.xml"
                    target_path.write_text(point_xml([xy], [1]), encoding="utf-8")
                    values = dict(target_path=str(target_path), anchor="首点", row_axis="Row 沿 Y")
                    with self.assertRaisesRegex(ValueError, "画布"):
                        prepare_target(values, template, mapping, self.plan, [0] * 64, SHAPE)

    def test_target_cannot_remove_failed_calibration_validation(self):
        # An affine truth must not validate a forced quadratic calibration.
        with patch("stm_calibration.detect_points", return_value=forward_truth(self.plan)):
            invalid = calibrate_once(self.plan, np.zeros(SHAPE), replace(self.cfg, distortion_type="quadratic"))
        self.assertFalse(invalid["export_allowed"])
        self.assertTrue(invalid["validation"]["model_blockers"])
        result = set_export_targets(invalid, forward_truth(COMMANDS[[0]]))
        self.assertFalse(result["export_allowed"])
        self.assertEqual(result["validation"]["model_blockers"], invalid["validation"]["model_blockers"])


if __name__ == "__main__":
    suite = unittest.defaultTestLoader.loadTestsFromTestCase(ArbitraryTargetTests)
    result = unittest.TextTestRunner(verbosity=2).run(suite)
    folder = Path(__file__).resolve().parent / "verification/arbitrary_targets"
    folder.mkdir(parents=True, exist_ok=True)
    report = dict(passed=result.wasSuccessful(), tests_run=result.testsRun,
                  failures=[name.id() for name, _ in result.failures],
                  errors=[name.id() for name, _ in result.errors],
                  independent_truth={"plan_count": 64, "target_counts": [1, 2, 7],
                      "plan_center": CP.tolist(), "read_center": CR.tolist(),
                      "A": A.tolist(), "B_quadratic": B.tolist(), "quadratic_scale": [140, 140],
                      "source_commands_ordered": COMMANDS.tolist()},
                  physical_write_read_validated=False)
    (folder / "backend_verification.json").write_text(json.dumps(report, ensure_ascii=False, indent=2), encoding="utf-8")
    raise SystemExit(0 if result.wasSuccessful() else 1)
