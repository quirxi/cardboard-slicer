#!/usr/bin/env python3
"""Unit tests for _polygon_from_loops (facet polygonization robustness).

The realistic-model tests surfaced this: boundary rings of facets from
photogrammetry scans can be self-intersecting; the buffer(0) repair may
return a MultiPolygon, which used to crash the polygonizer."""
import sys
import unittest
from pathlib import Path

from shapely.geometry import Polygon

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO))

import unfold


class PolygonFromLoopsTest(unittest.TestCase):
    def test_simple_ring(self):
        poly = unfold._polygon_from_loops(
            [Polygon([(0, 0), (10, 0), (10, 10), (0, 10)])])
        self.assertIsNotNone(poly)
        self.assertAlmostEqual(poly.area, 100.0)

    def test_bowtie_ring_does_not_crash(self):
        # a self-intersecting ring (like scan boundary loops): buffer(0)
        # repairs it - this used to raise AttributeError on the resulting
        # single Polygon taken from a MultiPolygon. The exact repaired
        # geometry is a GEOS implementation detail, so we only assert that
        # a valid non-empty polygon comes out within the ring's hull.
        bowtie = Polygon([(0, 0), (10, 10), (10, 0), (0, 10)])
        self.assertFalse(bowtie.is_valid)
        poly = unfold._polygon_from_loops([bowtie])
        self.assertIsNotNone(poly)
        self.assertTrue(poly.is_valid)
        self.assertFalse(poly.is_empty)
        self.assertGreater(poly.area, 0.0)
        self.assertLessEqual(poly.area, bowtie.convex_hull.area)

    def test_ring_with_hole(self):
        outer = Polygon([(0, 0), (10, 0), (10, 10), (0, 10)])
        inner = Polygon([(4, 4), (6, 4), (6, 6), (4, 6)])
        poly = unfold._polygon_from_loops([outer, inner])
        self.assertIsNotNone(poly)
        self.assertAlmostEqual(poly.area, 96.0)
        self.assertEqual(len(poly.interiors), 1)

    def test_empty_input(self):
        self.assertIsNone(unfold._polygon_from_loops([]))

    def test_degenerate_ring_is_dropped(self):
        # a zero-area ring (collinear points) must not break the result
        line_ring = Polygon([(0, 0), (5, 0), (10, 0)])
        poly = unfold._polygon_from_loops([line_ring])
        self.assertIsNone(poly)


if __name__ == "__main__":
    unittest.main()
