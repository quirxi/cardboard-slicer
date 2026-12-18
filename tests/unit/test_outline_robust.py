#!/usr/bin/env python3
"""Unit tests for the validated union in net_outline and the nest width fix.

Regression coverage for two bugs seen on a real teardrop sheet:

- GEOS's cascaded unary_union can silently return a SHRUNKEN result
  (observed: ~19,000 mm^2 lost when two adjacent glue tabs sharing an
  edge were unioned with a fan of facets). net_outline() now validates
  full input coverage and repairs via a fallback ladder.
- The nest Phase-1 new-shelf path only checked a candidate's HEIGHT
  against the shelf top, so a candidate wider than the usable width
  was placed with its bbox past the sheet edge.
"""
import sys
import unittest
from pathlib import Path
from shapely.geometry import Polygon, box
from shapely.errors import GEOSException

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO))

import shapely
import slicer
import unfold


def fan_and_adjacent_tabs():
    """Facet fan plus two tabs that share an edge (the shrink trigger)."""
    geoms = []
    for i in range(8):
        a = i * 10.0
        b = a + 10.0
        geoms.append(Polygon([(0.0, 0.0), (100.0, a), (100.0, b)]))
    # two tabs attached to the fan tip, sharing the edge x = 100
    geoms.append(Polygon([(100.0, 0.0), (130.0, 0.0), (130.0, 5.0),
                          (100.0, 5.0)]))
    geoms.append(Polygon([(100.0, 5.0), (130.0, 5.0), (130.0, 10.0),
                          (100.0, 10.0)]))
    return geoms


class FullyCoversTest(unittest.TestCase):
    def test_true_for_contained_and_boundary_touch(self):
        result = box(0, 0, 10, 10)
        geoms = [box(1, 1, 2, 2), box(0, 0, 10, 5)]
        self.assertTrue(unfold._fully_covers(result, geoms))

    def test_false_for_sticking_out_geometry(self):
        result = box(0, 0, 10, 10)
        self.assertFalse(unfold._fully_covers(result, [box(9, 9, 11, 11)]))


class CoverageUnionTest(unittest.TestCase):
    def setUp(self):
        self.geoms = fan_and_adjacent_tabs()
        self.total = sum(g.area for g in self.geoms)

    def test_plain_union_covers_inputs(self):
        result = unfold._coverage_union(self.geoms)
        self.assertGreaterEqual(result.area, self.total - 1e-6)
        self.assertTrue(unfold._fully_covers(result, self.geoms))

    def test_repairs_silently_shrunken_union(self):
        """A union that 'succeeds' but loses area must be detected and
        rebuilt (regression for the GEOS shrink behind the overlapping
        teardrop nets)."""
        real_union_all = unfold._union_all
        shrunken = self.geoms[0]  # valid polygon, far too small
        calls = []

        def fake_union_all(geoms):
            calls.append(1)
            if len(calls) == 1:
                return shrunken  # simulate the silent GEOS shrink
            return real_union_all(geoms)

        unfold._union_all = fake_union_all
        try:
            result = unfold._coverage_union(self.geoms)
        finally:
            unfold._union_all = real_union_all
        self.assertTrue(unfold._fully_covers(result, self.geoms))
        self.assertGreaterEqual(result.area, self.total - 1e-6)

    def test_repairs_via_incremental_union_without_grid_overlay(self):
        """When the grid-snapped retry is unavailable (old GEOS), the
        per-geometry incremental union must still restore coverage."""
        real_union_all = unfold._union_all
        real_shapely_union_all = shapely.union_all
        shrunken = self.geoms[0]

        unfold._union_all = lambda geoms: shrunken
        shapely.union_all = lambda *a, **k: (_ for _ in ()).throw(
            TypeError("no overlay precision"))
        try:
            result = unfold._coverage_union(self.geoms)
        finally:
            unfold._union_all = real_union_all
            shapely.union_all = real_shapely_union_all
        self.assertTrue(unfold._fully_covers(result, self.geoms))
        self.assertGreaterEqual(result.area, self.total - 1e-6)


class NetOutlineCoversNetTest(unittest.TestCase):
    def test_outline_covers_facets_and_tabs(self):
        """The packing footprint must contain every facet and glue tab,
        including tabs that share an edge (the shrink trigger)."""
        net = unfold.Net()
        net.polys[0] = Polygon([(0, 0), (100, 0), (100, 50), (0, 50)])
        net.polys[1] = Polygon([(0, 0), (100, 0), (100, -50), (0, -50)])
        # adjacent tabs sharing the edge y = 0 / attach on the same edge
        net.tabs = [(0, Polygon([(100, 0), (130, 0), (130, 8), (100, 8)])),
                    (1, Polygon([(100, 0), (130, 0), (130, -8), (100, -8)]))]
        outline = unfold.net_outline(net)
        for poly in net.polys.values():
            self.assertLessEqual(poly.difference(outline).area, 0.01)
        for _fid, tab in net.tabs:
            self.assertLessEqual(tab.difference(outline).area, 0.01)


class NestUsableWidthTest(unittest.TestCase):
    def _placed_bounds(self, parts, sheet_w, sheet_h, margin):
        sheets = slicer.nest(parts, sheet_w, sheet_h, margin, rotate=True)
        out = []
        for sheet in sheets:
            for p in sheet.parts:
                out.append(tuple(
                    shapely.affinity.translate(p.part.polygon,
                                               p.x, p.y).bounds))
        return sheets, out

    def test_long_part_never_past_the_sheet_edge(self):
        """A 100x8 strip fits the 90x90 usable area only diagonally;
        the small-area 100x8 candidate must not be placed (regression
        for the Phase-1 new-shelf path ignoring the usable width)."""
        part = slicer.Part(0, 0.0, Polygon(
            [(0, 0), (100, 0), (100, 8), (0, 8)]), tag="T1")
        _sheets, bounds = self._placed_bounds([part], 100.0, 100.0, 5.0)
        self.assertEqual(len(bounds), 1)
        x0, y0, x1, y1 = bounds[0]
        self.assertGreaterEqual(x0, 5.0 - 1e-6)
        self.assertGreaterEqual(y0, 5.0 - 1e-6)
        self.assertLessEqual(x1, 95.0 + 1e-6)
        self.assertLessEqual(y1, 95.0 + 1e-6)

    def test_part_fitting_no_angle_still_aborts(self):
        part = slicer.Part(0, 0.0, Polygon(
            [(0, 0), (200, 0), (200, 10), (0, 10)]), tag="T2")
        with self.assertRaises(SystemExit):
            slicer.nest([part], 100.0, 100.0, 5.0, rotate=True)


if __name__ == "__main__":
    unittest.main()
