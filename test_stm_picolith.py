"""Behavior checks for template preservation and explicit array interpretation."""
from pathlib import Path
import tempfile
import unittest
import xml.etree.ElementTree as ET

import numpy as np

from stm_picolith import load_picolith, write_picolith


POINT = "<Point><PointX>103</PointX><PointY>104</PointY><ColorIndex>0</ColorIndex></Point>"
ARRAY = ("<RectArray><RowNumber>8</RowNumber><ColNumber>8</ColNumber>"
         "<RowDistance>40</RowDistance><ColDistance>40</ColDistance>" + POINT + "</RectArray>")
COLORS = ("<Colors><Color id='1'><Operation name='Bias'>Unspecified 0</Operation>"
          "<Operation name='Pause Time'>Specified 0.1</Operation></Color>"
          "<Color id='2'><Operation name='Bias'>Specified 2.50</Operation></Color></Colors>")


class PicoLithTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.directory = Path(self.tmp.name)

    def source(self, primitives=ARRAY):
        path = self.directory / "输入.xml"
        path.write_text("<?xml version='1.0'?><LithographyExperiment revision='test'>"
                        "<Primitives>" + primitives + "</Primitives>" + COLORS +
                        "<Note>preserve me</Note></LithographyExperiment>", encoding="utf-8")
        return path

    def test_8x8_geometry_and_xml_order(self):
        pattern = load_picolith(self.source(POINT + ARRAY + POINT))
        self.assertEqual(pattern.points.shape, (66, 2))
        np.testing.assert_array_equal(pattern.points[[0, 1, 2, 9, 64, 65]],
                                      [[103, 104], [103, 104], [143, 104], [103, 144], [383, 384], [103, 104]])
        self.assertEqual(pattern.color_indices, [0] * 66)
        self.assertEqual(len(pattern.warnings), 2)

    def test_asymmetric_array_center_and_row_axis(self):
        asymmetric = ARRAY.replace("<RowNumber>8", "<RowNumber>2").replace("<ColNumber>8", "<ColNumber>3")
        asymmetric = asymmetric.replace("<RowDistance>40", "<RowDistance>7").replace("<ColDistance>40", "<ColDistance>11")
        pattern = load_picolith(self.source(asymmetric), anchor="center", row_axis="x")
        np.testing.assert_array_equal(pattern.points, [[99.5, 93], [99.5, 104], [99.5, 115],
                                                       [106.5, 93], [106.5, 104], [106.5, 115]])

    def test_roundtrip_preserves_operations_metadata_and_source(self):
        source = self.source()
        original = source.read_bytes()
        pattern = load_picolith(source)
        corrected = pattern.points + [0.125, -0.75]
        destination = write_picolith(pattern, corrected, self.directory / "校正.xml")
        loaded = load_picolith(destination)
        np.testing.assert_array_equal(loaded.points, corrected)
        self.assertEqual(loaded.color_indices, pattern.color_indices)
        self.assertEqual(ET.tostring(loaded.tree.getroot().find("Colors")), ET.tostring(pattern.tree.getroot().find("Colors")))
        self.assertEqual(loaded.tree.getroot().attrib, {"revision": "test"})
        self.assertEqual(loaded.tree.getroot().findtext("Note"), "preserve me")
        self.assertEqual(len(loaded.tree.getroot().findall("Primitives/Point")), 64)
        self.assertEqual(source.read_bytes(), original)
        self.assertIsNotNone(pattern.tree.getroot().find("Primitives/RectArray"))

    def test_manual_pattern_requires_explicit_colors_for_changed_count(self):
        pattern = load_picolith(self.source())
        destination = self.directory / "manual.xml"
        with self.assertRaises(ValueError):
            write_picolith(pattern, [[1, 2], [3, 4]], destination)
        write_picolith(pattern, [[1, 2], [3, 4]], destination, color_indices=[0, 1])
        self.assertEqual(load_picolith(destination).color_indices, [0, 1])

    def test_original_cannot_be_overwritten(self):
        source = self.source()
        pattern = load_picolith(source)
        original = source.read_bytes()
        with self.assertRaisesRegex(ValueError, "不能覆盖"):
            write_picolith(pattern, pattern.points, source)
        self.assertEqual(source.read_bytes(), original)

    def test_unsupported_geometry_and_fields_fail(self):
        for geometry in ["<Line><StartX>1</StartX></Line>", POINT.replace("</Point>", "<Extra>1</Extra></Point>")]:
            with self.subTest(geometry=geometry), self.assertRaises(ValueError):
                load_picolith(self.source(geometry))

    def test_invalid_coordinates_and_counts_fail(self):
        for geometry in [POINT.replace("103", "nan"), ARRAY.replace("<RowNumber>8", "<RowNumber>1.5")]:
            with self.subTest(geometry=geometry), self.assertRaises(ValueError):
                load_picolith(self.source(geometry))
        pattern = load_picolith(self.source(POINT))
        for points in [[[float("inf"), 0]], [[0, 1, 2]], []]:
            with self.subTest(points=points), self.assertRaises(ValueError):
                write_picolith(pattern, points, self.directory / "invalid.xml")


if __name__ == "__main__":
    unittest.main()
