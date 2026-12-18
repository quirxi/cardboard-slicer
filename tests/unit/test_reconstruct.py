#!/usr/bin/env python3
"""Unit tests for the reconstruction cleanup helpers.

Residual self-overlap of a strongly curved net puts the same surface
patch twice into the reconstruction; both copies weld onto the same
original vertices and often end up with flipped winding (rendered as
black "holes" by viewers). _dedup_faces drops the duplicate copies,
_consistent_winding propagates one orientation over the 2-face edges.
"""
import sys
import unittest
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO))

import unfold


def tri(a, b, c):
    return np.array([a, b, c], dtype=np.int64)


def assert_same_cycle(test, got, a, b, c):
    """Faces are oriented cycles: (a,b,c) == (b,c,a) == (c,a,b)."""
    want = {(a, b, c), (b, c, a), (c, a, b)}
    test.assertIn(tuple(int(x) for x in got), want)


class DedupFacesTest(unittest.TestCase):
    def test_exact_duplicate_is_dropped(self):
        faces = np.array([tri(0, 1, 2), tri(3, 4, 5), tri(2, 1, 0)])
        out = unfold._dedup_faces(faces)
        # (2,1,0) is the same face as (0,1,2) - only winding differs
        self.assertEqual(len(out), 2)
        np.testing.assert_array_equal(out[0], tri(0, 1, 2))
        np.testing.assert_array_equal(out[1], tri(3, 4, 5))

    def test_faces_sharing_only_edges_are_kept(self):
        faces = np.array([tri(0, 1, 2), tri(1, 0, 3)])
        out = unfold._dedup_faces(faces)
        self.assertEqual(len(out), 2)

    def test_first_copy_keeps_its_orientation(self):
        faces = np.array([tri(0, 1, 2), tri(2, 1, 0)])
        out = unfold._dedup_faces(faces)
        np.testing.assert_array_equal(out[0], tri(0, 1, 2))

    def test_empty_input(self):
        out = unfold._dedup_faces(np.zeros((0, 3), dtype=np.int64))
        self.assertEqual(len(out), 0)


class ConsistentWindingTest(unittest.TestCase):
    def test_already_consistent_pair_is_untouched(self):
        # two faces sharing edge (1,2), traversed in opposite directions
        faces = np.array([tri(0, 1, 2), tri(1, 3, 2)])
        out = unfold._consistent_winding(faces)
        np.testing.assert_array_equal(out, faces)

    def test_flipped_neighbour_gets_reversed(self):
        # the second face traverses the shared edge (1,2) in the SAME
        # direction as the first one -> it must be reversed
        faces = np.array([tri(0, 1, 2), tri(1, 2, 3)])
        out = unfold._consistent_winding(faces)
        assert_same_cycle(self, out[1], 3, 2, 1)

    def test_propagation_across_a_strip(self):
        # fan around vertex 0: faces (0,1,2) (0,2,3) are consistent,
        # the third traverses the shared edge (0,3) in the same
        # direction as the second -> flipped back to (0,3,4)
        faces = np.array([tri(0, 1, 2), tri(0, 2, 3), tri(0, 4, 3)])
        out = unfold._consistent_winding(faces)
        assert_same_cycle(self, out[2], 0, 3, 4)

    def test_non_manifold_edge_is_left_alone(self):
        # three faces share edge (1,2): propagation must skip it
        # (no crash, no flip of the third face)
        faces = np.array([tri(0, 1, 2), tri(1, 3, 2), tri(1, 2, 4)])
        out = unfold._consistent_winding(faces)
        np.testing.assert_array_equal(out, faces)

    def test_disconnected_components_get_separate_seeds(self):
        # two independent consistent pairs: nothing may flip
        faces = np.array([tri(0, 1, 2), tri(1, 3, 2),
                          tri(4, 5, 6), tri(5, 7, 6)])
        out = unfold._consistent_winding(faces)
        np.testing.assert_array_equal(out, faces)

    def test_closed_tetrahedron_consistent_both_ways(self):
        # a closed tetrahedron with one face wound against the others:
        # the result must be consistent in either propagation direction
        base = np.array([tri(0, 2, 1), tri(0, 1, 3),
                         tri(0, 3, 2), tri(1, 2, 3)])
        out = unfold._consistent_winding(base)
        edges = {}
        for f in out.tolist():
            for u, v in ((f[0], f[1]), (f[1], f[2]), (f[2], f[0])):
                edges.setdefault((min(u, v), max(u, v)), []).append((u, v))
        for lst in edges.values():
            self.assertEqual(len(lst), 2)
            self.assertNotEqual(lst[0], lst[1],
                                "edge traversed twice in one direction")


if __name__ == "__main__":
    unittest.main()
