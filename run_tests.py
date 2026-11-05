"""Official source regression entry point (run with python -B run_tests.py)."""
from pathlib import Path
import unittest


ROOT = Path(__file__).resolve().parent
TEST_PATTERN = "test_*.py"


def build_suite():
    return unittest.TestLoader().discover(
        start_dir=str(ROOT), pattern=TEST_PATTERN, top_level_dir=str(ROOT)
    )


if __name__ == "__main__":
    result = unittest.TextTestRunner(verbosity=2).run(build_suite())
    raise SystemExit(0 if result.wasSuccessful() else 1)
