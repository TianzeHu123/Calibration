"""Guard the official regression entry point against silently omitted modules."""
import unittest
from pathlib import Path

from run_tests import build_suite


ROOT = Path(__file__).resolve().parent


def test_ids(suite):
    for item in suite:
        if isinstance(item, unittest.TestSuite):
            yield from test_ids(item)
        else:
            yield item.id()


class DiscoveryTests(unittest.TestCase):
    def test_shared_reader_methods_are_discovered(self):
        actual = set(test_ids(build_suite()))
        for module in ("stm_workbench.test_data_io", "stm_workbench.test_mi_reader"):
            with self.subTest(module=module):
                expected = set(test_ids(unittest.TestLoader().loadTestsFromName(module)))
                self.assertTrue(expected, "Reader module must contain tests")
                self.assertFalse(any("_FailedTest" in name for name in expected))
                self.assertFalse(expected - actual, f"Missing reader tests: {sorted(expected - actual)}")

    def test_legacy_stm_methods_remain_discovered(self):
        legacy = unittest.TestLoader().discover(str(ROOT), pattern="test_stm*.py", top_level_dir=str(ROOT))
        actual = set(test_ids(build_suite()))
        self.assertFalse(set(test_ids(legacy)) - actual)


if __name__ == "__main__":
    unittest.main()
