#!/usr/bin/env python3
"""Unit tests for the reduce module (reduce.py)."""
import importlib.util
import sys
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO))

import trimesh

import reduce as reduce_module
import slicer

CUBE = REPO / "tests/cube/cube.stl"

# fast-simplification is an optional dependency (reduced gracefully
# in the CLI); the geometry tests are skipped when it is absent
_HAVE_FAST_SIMPLIFICATION = (
    importlib.util.find_spec("fast_simplification") is not None)


class SimplifyMeshTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.mesh = slicer.load_mesh(str(CUBE), 1.0, None)

    @unittest.skipUnless(_HAVE_FAST_SIMPLIFICATION,
                         "fast-simplification is not installed")
    def test_no_op_above_target(self):
        out = reduce_module.simplify_to_count(self.mesh, 999)
        self.assertEqual(len(out.faces), len(self.mesh.faces))
        out = reduce_module.simplify_mesh(self.mesh, 100.0)
        self.assertEqual(len(out.faces), len(self.mesh.faces))

    @unittest.skipUnless(_HAVE_FAST_SIMPLIFICATION,
                         "fast-simplification is not installed")
    def test_count_target_is_respected(self):
        out = reduce_module.simplify_to_count(self.mesh, 8)
        self.assertLessEqual(len(out.faces), 8)
        self.assertGreaterEqual(len(out.faces), 4)

    @unittest.skipUnless(_HAVE_FAST_SIMPLIFICATION,
                         "fast-simplification is not installed")
    def test_minimum_of_four_faces(self):
        # a closed mesh cannot have fewer than 4 faces
        out = reduce_module.simplify_to_count(self.mesh, 1)
        self.assertEqual(len(out.faces), 4)

    @unittest.skipUnless(_HAVE_FAST_SIMPLIFICATION,
                         "fast-simplification is not installed")
    def test_percent_target(self):
        # 50 % of the cube's 12 faces = 6
        out = reduce_module.simplify_mesh(self.mesh, 50.0)
        self.assertLessEqual(len(out.faces), 6)

    def test_missing_dependency_raises(self):
        import unittest.mock
        with unittest.mock.patch.dict(sys.modules,
                                      {"fast_simplification": None}):
            with self.assertRaises(reduce_module.ReductionError):
                reduce_module.simplify_to_count(self.mesh, 4)


class OutputPathTest(unittest.TestCase):
    def _args(self, tmp):
        return SimpleNamespace(model=None, output_dir=Path(tmp),
                               _explicit_outdir=False)

    def test_percent_tag(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = reduce_module.output_path(self._args(tmp), CUBE, "10pct")
            self.assertEqual(path.name, "cube-10pct.stl")
            # no explicit --output-dir: next to the input file
            self.assertEqual(path.parent, CUBE.parent)

    def test_count_tag(self):
        with tempfile.TemporaryDirectory() as tmp:
            args = self._args(tmp)
            args._explicit_outdir = True
            path = reduce_module.output_path(args, CUBE, "500f")
            self.assertEqual(path, Path(tmp) / "cube-500f.stl")

    def test_model_override(self):
        with tempfile.TemporaryDirectory() as tmp:
            args = self._args(tmp)
            args.model = Path(tmp) / "custom.stl"
            path = reduce_module.output_path(args, CUBE, "10pct")
            self.assertEqual(path, args.model)


if __name__ == "__main__":
    unittest.main()
