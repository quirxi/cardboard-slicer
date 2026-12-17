#!/usr/bin/env python3
"""Unit tests for the CLI parameter validation (fast subprocess runs)."""
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
CUBE = REPO / "tests/cube/cube.stl"


def run_cli(*args):
    return subprocess.run(
        [sys.executable, str(REPO / "slicer.py"), *args],
        capture_output=True, text=True)


class CliValidationTest(unittest.TestCase):
    def assert_refused(self, proc, needle):
        self.assertNotEqual(proc.returncode, 0)
        combined = proc.stdout + proc.stderr
        self.assertIn(needle, combined,
                      f"expected {needle!r} in: {combined.strip()}")

    def test_reduce_to_minimum(self):
        proc = run_cli(str(CUBE), "--reduce-to", "3")
        self.assert_refused(proc, "must be at least 4")

    def test_reduce_to_and_faces_are_exclusive(self):
        proc = run_cli(str(CUBE), "--reduce-to", "300",
                       "--reduce-faces", "10")
        self.assert_refused(proc, "exactly one target")

    def test_reduce_faces_needs_input(self):
        proc = run_cli("--reduce-faces", "10")
        self.assert_refused(proc, "needs an input mesh")

    def test_layer_interlock_exclusive(self):
        proc = run_cli(str(CUBE), "--layer", "--interlock")
        self.assert_refused(proc, "cannot be combined")

    def test_unfold_interlock_exclusive(self):
        proc = run_cli(str(CUBE), "--unfold", "--interlock")
        self.assert_refused(proc, "--unfold cannot be combined")

    def test_version_reports_the_current_release(self):
        proc = run_cli("--version")
        self.assertEqual(proc.returncode, 0)
        from slicer import __version__
        self.assertIn(__version__, proc.stdout)


if __name__ == "__main__":
    unittest.main()
