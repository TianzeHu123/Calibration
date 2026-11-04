"""XML-level motion plan checks; these do not validate instrument operation."""
from copy import deepcopy
from pathlib import Path
import tempfile
import unittest
import xml.etree.ElementTree as ET

import numpy as np

from stm_picolith import load_picolith
from stm_preconditioning import build_preconditioning, export_preconditioning


def point(x=100, y=120, color=0):
    return f"<Point><PointX>{x}</PointX><PointY>{y}</PointY><ColorIndex>{color}</ColorIndex></Point>"


class PreconditioningTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.directory = Path(self.tmp.name)

    def source(self, primitives=None, bias="Specified 2.4", color_count=6, potential="Unspecified 0"):
        colors = "".join(
            f"<Color id='{index + 1}'><Operation name='Force SP'>Unspecified 0</Operation>"
            f"<Operation name='Bias'>{bias if index == 0 else 'Specified 1.5'}</Operation>"
            f"<Operation name='Tip Potential'>{potential}</Operation>"
            "<Operation name='Sample Potential'>Unspecified 0</Operation>"
            "<Operation name='Scan Speed'>Specified 0.5</Operation>"
            "<Operation name='Pause Time'>Specified 0.1</Operation></Color>"
            for index in range(color_count))
        path = self.directory / "正式.xml"
        path.write_text("<LithographyExperiment><Primitives>" + (primitives or point() + point(140, 120)) +
                        "</Primitives><Colors>" + colors + "</Colors><Note>untouched</Note></LithographyExperiment>",
                        encoding="utf-8")
        return path

    def test_axis_paths_are_symmetric_and_return_each_cycle(self):
        source = self.source()
        for axis, cycle in [("X", [[95, 120], [105, 120], [100, 120]]),
                            ("Y", [[100, 115], [100, 125], [100, 120]]),
                            ("XY", [[95, 120], [105, 120], [100, 120], [100, 115], [100, 125], [100, 120]])]:
            with self.subTest(axis=axis):
                plan = build_preconditioning(source, 0.2, axis, 10, 2)
                np.testing.assert_array_equal(plan["points"], [[100, 120]] + cycle + cycle)
                self.assertFalse(plan["report"]["hardware_nonwriting_validated"])
                self.assertFalse(plan["report"]["frequency_matching_validated"])

    def test_preview_export_roundtrip_preserves_source_formal_and_recipe(self):
        array = ("<RectArray><RowNumber>2</RowNumber><ColNumber>2</ColNumber>"
                 "<RowDistance>5</RowDistance><ColDistance>7</ColDistance>" + point() + "</RectArray>")
        source = self.source(array + point(160, 150, 2))
        original = source.read_bytes()
        original_root = ET.parse(source).getroot()
        plan = build_preconditioning(source, 0.2, "XY", 10, 2)
        result = export_preconditioning(plan, self.directory / "预运动.xml", self.directory / "合并.xml")
        pre = load_picolith(result["pre_path"])
        combined = load_picolith(result["combined_path"])
        np.testing.assert_array_equal(pre.points, plan["points"])
        np.testing.assert_array_equal(combined.points[len(pre.points):], load_picolith(source).points)
        self.assertEqual(source.read_bytes(), original)
        actual_primitives = list(combined.tree.getroot().find("Primitives"))[len(pre.points):]
        for expected, actual in zip(original_root.find("Primitives"), actual_primitives):
            self.assertEqual(ET.tostring(expected), ET.tostring(actual))
        original_colors = list(original_root.find("Colors"))
        combined_colors = list(combined.tree.getroot().find("Colors"))
        for used_index in {0, 2}:
            self.assertEqual(ET.tostring(original_colors[used_index]), ET.tostring(combined_colors[used_index]))
        first = deepcopy(original_colors[0])
        first.find("Operation[@name='Bias']").text = "Specified 0.2"
        self.assertEqual(ET.tostring(first), ET.tostring(pre.tree.getroot().find("Colors/Color")))
        self.assertEqual(plan["report"]["combined_pre_color_index"], 1)
        self.assertEqual(plan["report"]["nominal_pause_sum_s"], 1.3)
        self.assertEqual(combined.tree.getroot().findtext("Note"), "untouched")

    def test_offset_center_returns_to_formal_start(self):
        plan = build_preconditioning(self.source(), 0.2, "X", 8, 2, center_xy=[110, 125])
        np.testing.assert_array_equal(plan["points"],
                                      [[100, 120], [106, 125], [114, 125], [100, 120],
                                       [106, 125], [114, 125], [100, 120]])

    def test_fractional_endpoints_are_preserved_and_reported(self):
        plan = build_preconditioning(self.source(), 0.2, distance_px=11)
        self.assertTrue(plan["report"]["pre_points_have_noninteger_coordinates"])
        np.testing.assert_array_equal(plan["points"][1:3], [[94.5, 120], [105.5, 120]])
        self.assertTrue(any("小数坐标" in warning for warning in plan["report"]["warnings"]))

    def test_unspecified_formal_bias_needs_reference_and_blocks_combined(self):
        source = self.source(bias="Unspecified 0")
        with self.assertRaisesRegex(ValueError, "实际正式偏压"):
            build_preconditioning(source, 0.2)
        plan = build_preconditioning(source, 0.2, formal_bias_v=2.4)
        self.assertIsNone(plan["combined_tree"])
        self.assertIn("继承", plan["combined_block_reason"])
        export_preconditioning(plan, self.directory / "pre.xml")
        with self.assertRaisesRegex(ValueError, "继承"):
            export_preconditioning(plan, self.directory / "never_pre.xml", self.directory / "never_combined.xml")
        self.assertFalse((self.directory / "never_pre.xml").exists())

    def test_six_used_colors_allow_separate_only(self):
        source = self.source("".join(point(100 + index * 10, 120, index) for index in range(6)))
        plan = build_preconditioning(source, 0.2)
        self.assertIsNone(plan["combined_tree"])
        self.assertIn("第7组", plan["combined_block_reason"])
        export_preconditioning(plan, self.directory / "pre.xml")

    def test_reuse_existing_identical_low_recipe_even_if_color_is_used(self):
        source = self.source(point() + point(120, 120, 1))
        tree = ET.parse(source)
        tree.getroot().findall("Colors/Color")[1].find("Operation[@name='Bias']").text = "Specified 0.2"
        tree.write(source, encoding="utf-8")
        original_colors = ET.tostring(tree.getroot().find("Colors"))
        plan = build_preconditioning(source, 0.2)
        self.assertEqual(plan["report"]["combined_pre_color_index"], 1)
        self.assertEqual(ET.tostring(plan["combined_tree"].getroot().find("Colors")), original_colors)

    def test_append_only_within_six_slots(self):
        source = self.source(point() + point(120, 120, 1), color_count=2)
        plan = build_preconditioning(source, 0.2)
        self.assertEqual(plan["report"]["combined_pre_color_index"], 2)
        self.assertEqual(len(plan["combined_tree"].getroot().findall("Colors/Color")), 3)

    def test_bias_polarity_magnitude_and_reference_checks(self):
        source = self.source()
        for value in [-0.2, 0, 2.4, 3, float("nan"), float("inf")]:
            with self.subTest(value=value), self.assertRaises(ValueError):
                build_preconditioning(source, value)
        with self.assertRaisesRegex(ValueError, "不一致"):
            build_preconditioning(source, 0.2, formal_bias_v=2)
        source = self.source(bias="Specified -2.4")
        self.assertEqual(build_preconditioning(source, -0.2)["report"]["pre_bias_v"], -0.2)

    def test_potential_conflict_and_bad_color_schema_fail(self):
        source = self.source(potential="Specified 0.1")
        with self.assertRaisesRegex(ValueError, "Tip Potential"):
            build_preconditioning(source, 0.2)
        source = self.source()
        source.write_text(source.read_text(encoding="utf-8").replace("id='2'", "id='7'"), encoding="utf-8")
        with self.assertRaisesRegex(ValueError, "颜色表"):
            build_preconditioning(source, 0.2)
        with self.assertRaisesRegex(ValueError, "第7色"):
            build_preconditioning(self.source(color_count=7), 0.2)

    def test_invalid_motion_and_canvas_fail_without_clipping(self):
        source = self.source()
        for kwargs in [{"axis": "Z"}, {"distance_px": 0}, {"distance_px": 300},
                       {"distance_px": 1e-20},
                       {"distance_px": float("nan")}, {"cycles": 0}, {"cycles": 1.5},
                       {"cycles": True}, {"center_xy": [1]}, {"center_xy": [float("nan"), 100]}]:
            with self.subTest(kwargs=kwargs), self.assertRaises(ValueError):
                build_preconditioning(source, 0.2, **kwargs)

    def test_paths_and_stale_source_fail_before_any_write(self):
        source = self.source()
        plan = build_preconditioning(source, 0.2)
        for pre, combined in [(source, None), (self.directory / "pre.xml", source),
                              (self.directory / "same.xml", self.directory / "same.xml")]:
            with self.subTest(pre=pre, combined=combined), self.assertRaises(ValueError):
                export_preconditioning(plan, pre, combined)
        source.write_bytes(source.read_bytes() + b"\n")
        with self.assertRaisesRegex(ValueError, "已变化"):
            export_preconditioning(plan, self.directory / "stale.xml")
        self.assertFalse((self.directory / "stale.xml").exists())


if __name__ == "__main__":
    unittest.main()
