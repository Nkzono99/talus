"""Run all V1 tests, rejecting accidental opt-in skips and missing scientific dependencies."""
import os
from pathlib import Path
import sys
import unittest

repo = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(repo))
fixtures = os.environ.get("PLASMASIM_FIXTURES")
if not fixtures or not (Path(fixtures) / "linear").is_dir():
    sys.exit("Set PLASMASIM_PYTHON_FIXTURES at CMake configure time to the V1 solver fixtures; no integration tests may be skipped")
suite = unittest.defaultTestLoader.discover(str(repo / "tests/python"), pattern="test_pyviz*.py")
result = unittest.TextTestRunner(verbosity=2).run(suite)
sys.exit(0 if result.wasSuccessful() and not result.skipped and result.testsRun >= 25 else 1)
