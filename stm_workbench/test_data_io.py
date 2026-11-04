"""Exchange tests, including nonconsecutive GWY channels and malformed inputs."""
import io
import struct
import tempfile
import unittest
from pathlib import Path

import numpy as np

from stm_workbench.data_io import GSF_MAGIC, gsf_bytes, load_bytes, load_file, save_gsf


def gwy_object(type_name, fields):
    parts = []
    for key, kind, value in fields:
        prefix = key.encode("utf-8") + b"\0" + kind.encode("ascii")
        if kind == "o":
            payload = value
        elif kind == "s":
            payload = value.encode("utf-8") + b"\0"
        elif kind == "D":
            arr = np.asarray(value, dtype="<f8").ravel()
            payload = struct.pack("<I", arr.size) + arr.tobytes()
        else:
            payload = struct.pack("<" + kind, value)
        parts.append(prefix + payload)
    body = b"".join(parts)
    return type_name.encode("ascii") + b"\0" + struct.pack("<I", len(body)) + body


def gwy_field(data, xy_unit="m", z_unit="A"):
    data = np.asarray(data)
    return gwy_object("GwyDataField", [
        ("data", "D", data),  # Do not rely on component ordering.
        ("yres", "i", data.shape[0]), ("xres", "i", data.shape[1]),
        ("xreal", "d", data.shape[1] * .25e-9),
        ("yreal", "d", data.shape[0] * .50e-9),
        ("si_unit_xy", "o", gwy_object("GwySIUnit", [("unitstr", "s", xy_unit)])),
        ("si_unit_z", "o", gwy_object("GwySIUnit", [("unitstr", "s", z_unit)])),
    ])


def sample_gwy():
    return b"GWYP" + gwy_object("GwyContainer", [
        ("/7/data", "o", gwy_field(np.arange(12).reshape(3, 4))),
        ("/7/data/title", "s", "电流"),
        ("/7/mask", "o", gwy_field(np.array([[0, 1, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0]]))),
        ("/2/data", "o", gwy_field(np.ones((2, 3)), z_unit="m")),
        ("/2/data/title", "s", "高度"),
        ("/2/meta", "o", gwy_object("GwyContainer", [("Bias", "s", "0.1 V")])),
    ])


class GsfTests(unittest.TestCase):
    def test_round_trip_non_square_physical_units_and_rows(self):
        data = np.arange(15, dtype=float).reshape(3, 5)
        data[1, 2] = np.nan
        raw = gsf_bytes(data, .17, .31, "nm", {"title": "校正 STM", "matrix": [[1, 0], [0, 1]]})
        item = load_bytes("test.gsf", raw)[0]
        np.testing.assert_allclose(item["data"], data * 1e-9, rtol=1e-6)
        self.assertAlmostEqual(item["dx_nm"], .17)
        self.assertAlmostEqual(item["dy_nm"], .31)
        self.assertEqual(item["title"], "校正 STM")
        self.assertEqual(item["z_unit"], "m")
        self.assertEqual(item["metadata"]["invalid_pixels"], 1)
        self.assertTrue(item["metadata"]["physical_scale_known"])

    def test_file_api(self):
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder) / "test.gsf"
            save_gsf(path, np.eye(3), 1, 2, "A")
            self.assertEqual(load_file(path)[0]["data"].shape, (3, 3))

    def test_padding_all_alignments(self):
        for n in range(4):
            raw = gsf_bytes(np.ones((2, 3)), 1, 1, "m", {"title": "a" * n})
            self.assertEqual(load_bytes("test.gsf", raw)[0]["data"].shape, (2, 3))

    def test_missing_units_and_sizes_are_unknown(self):
        header = GSF_MAGIC + b"XRes = 2\nYRes = 2\n"
        raw = header + b"\0" * (4 - len(header) % 4) + np.ones(4, dtype="<f4").tobytes()
        item = load_bytes("unknown.gsf", raw)[0]
        self.assertIsNone(item["dx_nm"])
        self.assertFalse(item["metadata"]["physical_scale_known"])

    def test_current_unit_A_is_not_angstrom(self):
        header = GSF_MAGIC + b"XRes=2\nYRes=2\nXReal=2\nYReal=2\nXYUnits=A\n"
        raw = header + b"\0" * (4 - len(header) % 4) + np.ones(4, dtype="<f4").tobytes()
        self.assertIsNone(load_bytes("test.gsf", raw)[0]["dx_nm"])

    def test_reject_truncated_and_trailing_bytes(self):
        raw = gsf_bytes(np.eye(3), 1, 2)
        for broken in (raw[:-1], raw + b"x", GSF_MAGIC + b"XRes=3\nYRes=3"):
            with self.assertRaises(ValueError):
                load_bytes("test.gsf", broken)

    def test_reject_invalid_dimensions_and_scale(self):
        for dx in (None, 0, -1, float("nan")):
            with self.assertRaises(ValueError):
                gsf_bytes(np.eye(3), dx, 1)
        with self.assertRaises(ValueError):
            gsf_bytes(np.full((3, 3), np.nan), 1, 1)

    def test_reject_duplicate_fields(self):
        header = GSF_MAGIC + b"XRes=2\nXRes=2\nYRes=2\n"
        raw = header + b"\0" * (4 - len(header) % 4) + np.ones(4, dtype="<f4").tobytes()
        with self.assertRaises(ValueError):
            load_bytes("test.gsf", raw)


class GwyTests(unittest.TestCase):
    def test_multiple_channels_and_mask(self):
        channels = load_bytes("test.gwy", sample_gwy())
        self.assertEqual([x["channel_id"] for x in channels], [2, 7])
        current = channels[1]
        self.assertEqual(current["title"], "电流")
        self.assertTrue(np.isnan(current["data"][0, 1]))
        self.assertEqual(current["data"][2, 3], 11)
        self.assertAlmostEqual(current["dx_nm"], .25)
        self.assertAlmostEqual(current["dy_nm"], .5)
        self.assertEqual(channels[0]["metadata"]["source_metadata"]["Bias"], "0.1 V")

    def test_select_nonconsecutive_channel_id_and_title(self):
        for selector in (7, "7", "电流"):
            self.assertEqual(load_bytes("test.gwy", sample_gwy(), selector)[0]["channel_id"], 7)
        with self.assertRaises(ValueError):
            load_bytes("test.gwy", sample_gwy(), 0)

    def test_reject_truncated_and_appended_data(self):
        raw = sample_gwy()
        for broken in (raw[:20], raw[:-1], raw + b"x"):
            with self.assertRaises(ValueError):
                load_bytes("test.gwy", broken)

    def test_reject_wrong_data_array_length(self):
        field = gwy_object("GwyDataField", [("xres", "i", 5), ("yres", "i", 5), ("data", "D", [1, 2])])
        with self.assertRaises(ValueError):
            load_bytes("test.gwy", b"GWYP" + gwy_object("GwyContainer", [("/0/data", "o", field)]))

    def test_reject_bad_mask_size(self):
        raw = b"GWYP" + gwy_object("GwyContainer", [
            ("/0/data", "o", gwy_field(np.eye(3))),
            ("/0/mask", "o", gwy_field(np.eye(2)))])
        with self.assertRaises(ValueError):
            load_bytes("test.gwy", raw)

    def test_gwy_si_unit_ignores_prefix_per_spec(self):
        raw = b"GWYP" + gwy_object("GwyContainer", [("/0/data", "o", gwy_field(np.eye(3), "nm", "pA"))])
        item = load_bytes("test.gwy", raw)[0]
        self.assertAlmostEqual(item["dx_nm"], .25)
        self.assertEqual(item["z_unit"], "A")


class NumpyTests(unittest.TestCase):
    def npy(self, array):
        stream = io.BytesIO()
        np.save(stream, array)
        return stream.getvalue()

    def test_npy_unknown_scale_and_manual_override(self):
        raw = self.npy(np.eye(4))
        self.assertIsNone(load_bytes("test.npy", raw)[0]["dx_nm"])
        item = load_bytes("test.npy", raw, dx_nm=.2, dy_nm=.3)[0]
        self.assertTrue(item["metadata"]["physical_scale_known"])
        self.assertEqual(item["metadata"]["scale_source"], "manual_override")
        with self.assertRaises(ValueError):
            load_bytes("test.npy", raw, dx_nm=.2)

    def test_npz_roundtrip_and_mask(self):
        stream = io.BytesIO()
        valid = np.ones((3, 3), dtype=bool)
        valid[0, 0] = False
        np.savez_compressed(stream, data=np.eye(3), valid_mask=valid, dx_nm=.2, dy_nm=.3,
                            z_unit="nm", metadata_json='{"source":"test"}')
        item = load_bytes("test.npz", stream.getvalue())[0]
        self.assertTrue(np.isnan(item["data"][0, 0]))
        self.assertEqual(item["dx_nm"], .2)
        self.assertEqual(item["z_unit"], "nm")

    def test_no_pickle_objects_or_rgb(self):
        for data in (np.array({"a": 1}, dtype=object), np.ones((3, 3, 3)), np.eye(3).astype(complex)):
            with self.assertRaises(ValueError):
                load_bytes("test.npy", self.npy(data))

    def test_fortran_order(self):
        data = np.asfortranarray(np.arange(12).reshape(3, 4))
        np.testing.assert_array_equal(load_bytes("test.npy", self.npy(data))[0]["data"], data)

    def test_malicious_npy_shape_is_rejected_before_allocation(self):
        stream = io.BytesIO()
        np.lib.format.write_array_header_1_0(stream, {"descr": "<f8", "fortran_order": False, "shape": (9999999, 9999999)})
        with self.assertRaises(ValueError):
            load_bytes("test.npy", stream.getvalue())


if __name__ == "__main__":
    unittest.main()
