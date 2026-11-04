"""MI numeric scale, scan orientation, multiple buffers and damaged files."""
import unittest

import numpy as np

from stm_workbench.mi_reader import read_mi


def sample_mi(data=None, encoding="BINARY", extra_global=(), buffers=None):
    if data is None:
        data = np.array([[1, 2, 3], [4, 5, 6]])
    if buffers is None:
        buffers = [("Topography", "Trace", "um", .43, data)]
    lines = [("fileType", "Image"), ("xPixels", data.shape[1]),
             ("yPixels", data.shape[0]), ("xLength", 3e-9),
             ("yLength", 4e-9), ("scanUp", "FALSE"),
             ("scanAngle", "30"), ("scanSpeed", "8.2")]
    lines.extend(extra_global)
    payload = []
    dtype = "<i4" if encoding == "BINARY_32" else "<i2"
    for title, direction, unit, extent, values in buffers:
        lines.extend([("bufferLabel", title), ("direction", direction),
                      ("bufferUnit", unit), ("bufferRange", extent)])
        payload.append(np.asarray(values, dtype=dtype).tobytes())
    lines.append(("data", encoding))
    return "".join(f"{key:14s}{value}\n" for key, value in lines).encode() + b"".join(payload)


class MiTests(unittest.TestCase):
    def test_binary16_signed_si_scale_and_row_direction(self):
        data = np.array([[-32768, -1, 0], [1, 16384, 32767]])
        item = read_mi(sample_mi(data), "test.mi")[0]
        np.testing.assert_allclose(item["data"], data[::-1] * .43e-6 / 32768)
        self.assertEqual(item["z_unit"], "m")
        self.assertAlmostEqual(item["dx_nm"], 1)
        self.assertAlmostEqual(item["dy_nm"], 2)
        self.assertEqual(item["metadata"]["scan_direction"], "top_to_bottom")
        self.assertEqual(item["metadata"]["source_fields"]["scanAngle"], "30")

    def test_binary32_negative_extremes_and_current_units(self):
        data = np.array([[-2147483648, 2147483647], [0, 123456]], dtype="<i4")
        raw = sample_mi(data, "BINARY_32", buffers=[("Current", "Trace", "nA", 10, data)])
        item = read_mi(raw, "test.MI")[0]
        np.testing.assert_allclose(item["data"], data[::-1] * 1e-8 / 2147483648)
        self.assertEqual(item["z_unit"], "A")

    def test_retrace_not_mirrored_and_unique_titles(self):
        data = np.arange(6).reshape(2, 3)
        buffers = [("Topography", "Trace", "nm", 32768, data),
                   ("Topography", "Retrace", "nm", 32768, data + 10)]
        result = read_mi(sample_mi(data, buffers=buffers), "test.mi")
        np.testing.assert_allclose(result[1]["data"], (data + 10)[::-1] * 1e-9)
        self.assertEqual([c["title"] for c in result], ["Topography (Trace)", "Topography (Retrace)"])
        self.assertEqual([c["channel_id"] for c in result], [0, 1])
        self.assertEqual(result[1]["metadata"]["source_channel_fields"]["direction"], "Retrace")

    def test_scan_up_and_reverse_flags_do_not_double_flip(self):
        raw = sample_mi(extra_global=[("reverseX", "TRUE"), ("reverseY", "TRUE")])
        raw_up = raw.replace(b"scanUp        FALSE", b"scanUp        TRUE")
        np.testing.assert_array_equal(read_mi(raw, "a.mi")[0]["data"], read_mi(raw_up, "b.mi")[0]["data"])

    def test_missing_physical_scale_is_unknown(self):
        raw = sample_mi().replace(b"xLength       3e-09\n", b"")
        item = read_mi(raw, "test.mi")[0]
        self.assertIsNone(item["dx_nm"])
        self.assertFalse(item["metadata"]["physical_scale_known"])

    def test_blank_encoding_and_crlf_headers(self):
        raw = sample_mi().replace(b"data          BINARY\n", b"data          \n")
        self.assertEqual(read_mi(raw, "test.mi")[0]["data"].shape, (2, 3))
        end = raw.index(b"data          \n") + len(b"data          \n")
        raw = raw[:end].replace(b"\n", b"\r\n") + raw[end:]
        self.assertEqual(read_mi(raw, "test.mi")[0]["data"].shape, (2, 3))

    def test_reject_truncated_and_trailing_data(self):
        raw = sample_mi()
        for broken in (raw[:-1], raw + b"x", raw[:30]):
            with self.assertRaises(ValueError):
                read_mi(broken, "test.mi")

    def test_declared_thumbnail_trailer_does_not_change_image_channels(self):
        values = np.arange(24).reshape(4, 6)
        buffers = [("Topography", "Trace", "nm", 32768, values),
                   ("Current", "Retrace", "nA", 10, values + 100)]
        thumbnail = bytes(range(36))  # 4x3 pixels, three separate uint8 planes.
        for encoding in ("BINARY", "BINARY_32"):
            plain = sample_mi(values, encoding, buffers=buffers)
            raw = sample_mi(values, encoding, extra_global=[("thumbnail", "4x3")], buffers=buffers) + thumbnail
            actual, expected = read_mi(raw, "thumbnail.mi"), read_mi(plain, "plain.mi")
            self.assertEqual(len(actual), 2)
            for result, reference in zip(actual, expected):
                np.testing.assert_array_equal(result["data"], reference["data"])
                self.assertEqual(result["dx_nm"], reference["dx_nm"])
                self.assertEqual(result["dy_nm"], reference["dy_nm"])
                self.assertEqual(result["z_unit"], reference["z_unit"])
                self.assertEqual(result["metadata"]["source_thumbnail"]["bytes"], 36)
                self.assertFalse(result["metadata"]["source_thumbnail"]["used_for_analysis"])

    def test_declared_thumbnail_is_still_checked_for_truncation_and_unknown_bytes(self):
        image = sample_mi(extra_global=[("thumbnail", "4x3")])
        complete = image + bytes(36)
        for broken, reason in [(image[:-1], "图像数据不完整"), (complete[:-1], "缩略图数据不完整"),
                               (complete + b"x", "无法识别的尾部"),
                               (sample_mi() + bytes(36), "无法识别的尾部")]:
            with self.assertRaisesRegex(ValueError, reason):
                read_mi(broken, "damaged.mi")

    def test_invalid_thumbnail_dimensions_rejected(self):
        for dimensions in ("256", "4x", "0x4", "-1x4", "999999999x999999999"):
            with self.assertRaisesRegex(ValueError, "缩略图尺寸"):
                read_mi(sample_mi(extra_global=[("thumbnail", dimensions)]), "invalid.mi")

    def test_reject_unsupported_encoding_and_spectroscopy(self):
        for raw in (sample_mi(encoding="ASCII"), sample_mi().replace(b"fileType      Image", b"fileType      Spectroscopy")):
            with self.assertRaises(ValueError):
                read_mi(raw, "test.mi")

    def test_reject_invalid_range_and_dimensions(self):
        for raw in (sample_mi().replace(b"bufferRange   0.43", b"bufferRange   nan"),
                    sample_mi().replace(b"xPixels       3", b"xPixels       -3"),
                    sample_mi().replace(b"yLength       4e-09", b"yLength       -1"),
                    sample_mi(extra_global=[("xPixels", "3")])):
            with self.assertRaises(ValueError):
                read_mi(raw, "test.mi")


if __name__ == "__main__":
    unittest.main()
