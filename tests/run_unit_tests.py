#!/usr/bin/env python3
"""Run the unit tests (tests/unit/test_*.py) with the stdlib unittest
runner - no pytest or other dependencies required."""
import sys
import unittest
from pathlib import Path

UNIT_DIR = Path(__file__).resolve().parent / "unit"
sys.path.insert(0, str(UNIT_DIR))

suite = unittest.defaultTestLoader.discover(
    start_dir=str(UNIT_DIR), pattern="test_*.py", top_level_dir=str(UNIT_DIR))
result = unittest.TextTestRunner(verbosity=2).run(suite)
sys.exit(0 if result.wasSuccessful() else 1)
