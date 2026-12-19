#!/usr/bin/env python3
"""Unit tests for tab and label collision avoidance.

Covers the two PR #111 mechanisms:

- glue tabs walk a deterministic ladder when they would overlap
  another tab or a foreign facet of their own net: other side of the
  edge first, then a shrunk base (75 %, 50 %), then the tab is dropped
  (the edge keeps its number so the glue pair stays complete);
- number labels keep a size-dependent minimum clearance (2.0 mm at the
  full 2.5 mm font, 1.5 mm at the readability floor, linear between).
"""
import sys
import unittest
from pathlib import Path

import numpy as np
from shapely.geometry import Polygon

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO))

import unfold


class _FakeFacet:
    """Duck-typed Facet whose local2d applies a 2D offset."""

    def __init__(self, fid: int, dx: float = 0.0, dy: float = 0.0):
        self.fid = fid
        self.dx = dx
        self.dy = dy

    def local2d(self, pts) -> np.ndarray:
        p = np.asarray(pts, dtype=float)[:, :2]
        return p + np.array([self.dx, self.dy])


def build_net(boxes: list[tuple[float, float, float, float]]) -> unfold.Net:
    """One net from axis-aligned facet rectangles (identity placement)."""
    net = unfold.Net()
    for i, (x0, y0, x1, y1) in enumerate(boxes):
        net.facets.append(i)
        net.polys[i] = Polygon([(x0, y0), (x1, y0), (x1, y1), (x0, y1)])
        net.placement[i] = (np.eye(2), np.zeros(2))
    return net


def run_pass(facets, boxes, cuts) -> unfold.Net:
    """Run add_tabs_and_numbers on a synthetic world; return the net.

    facets are _FakeFacet instances (their local2d offset maps the
    shared world edge into each side's net frame), boxes are the facet
    rectangles in the net frame, cuts are (ida, idb, vi, vj) pairs
    against vertices [(0, 0, 0), (10, 0, 0)].
    """
    nets = [build_net(boxes)]
    vertices = np.array([[0.0, 0.0, 0.0], [10.0, 0.0, 0.0]])
    unfold.add_tabs_and_numbers(nets, facets, cuts, vertices,
                                net_labels_mode="none",
                                orient_marks_mode="none")
    return nets[0]


class LabelGapTest(unittest.TestCase):
    def test_full_font_gets_two_mm(self):
        self.assertAlmostEqual(unfold._label_gap(2.5), 2.0)

    def test_floor_font_gets_one_point_five_mm(self):
        self.assertAlmostEqual(unfold._label_gap(1.5), 1.5)

    def test_linear_in_between(self):
        self.assertAlmostEqual(unfold._label_gap(2.0), 1.75)


class LabelFreeClearanceTest(unittest.TestCase):
    """_label_free must enforce the size-dependent minimum clearance."""

    def _placed_box(self) -> np.ndarray:
        return unfold._label_box(np.array([0.0, 0.0]), 0.0, 1, 2.5)

    def test_clear_gap_is_free(self):
        placed = [self._placed_box()]
        # label boxes are 3.0 mm tall at size 2.5: centres 5.001 mm
        # apart leave a 2.001 mm gap (> the 2.0 mm clearance)
        self.assertTrue(unfold._label_free(np.array([0.0, 5.001]), 0.0,
                                           2, 2.5, placed))

    def test_touching_the_clearance_is_not_free(self):
        placed = [self._placed_box()]
        # centres exactly 5.0 mm apart -> boxes exactly 2.0 mm apart:
        # the clearance demands strictly MORE than the gap
        self.assertFalse(unfold._label_free(np.array([0.0, 5.0]), 0.0,
                                            2, 2.5, placed))

    def test_overlapping_is_not_free(self):
        placed = [self._placed_box()]
        self.assertFalse(unfold._label_free(np.array([0.0, 4.0]), 0.0,
                                            2, 2.5, placed))

    def test_shrunk_font_needs_less_clearance(self):
        placed = [self._placed_box()]
        # at the 1.5 mm floor the clearance drops to 1.5 mm and the
        # box is only 1.8 mm tall (half_w 0.9): centres 3.9 mm apart
        # leave exactly the 1.5 mm gap -> still blocked, a hair more
        # is free
        self.assertFalse(unfold._label_free(np.array([0.0, 3.9]), 0.0,
                                            2, 1.5, placed))
        self.assertTrue(unfold._label_free(np.array([0.0, 3.901]), 0.0,
                                           2, 1.5, placed))


class TabPolygonBaseScaleTest(unittest.TestCase):
    def test_base_scale_shrinks_the_base_and_the_area(self):
        poly = Polygon([(0, 0), (50, 0), (50, 50), (0, 50)])
        seg = ((10.0, 0.0), (40.0, 0.0))
        full = unfold._tab_polygon(poly, seg)
        half = unfold._tab_polygon(poly, seg, base_scale=0.5)
        self.assertIsNotNone(full)
        self.assertIsNotNone(half)
        self.assertLess(half.area, full.area)
        # the shrunk tab's attachment base is centred on the edge
        # midpoint and has half the length (the tab grows to -y, so
        # the base sits at the maximum y of the polygon)
        base_y = max(c[1] for c in half.exterior.coords)
        xs = sorted(c[0] for c in half.exterior.coords if c[1] == base_y)
        self.assertAlmostEqual(xs[0], 17.5)
        self.assertAlmostEqual(xs[-1], 32.5)

    def test_default_call_matches_full_scale(self):
        poly = Polygon([(0, 0), (50, 0), (50, 50), (0, 50)])
        seg = ((10.0, 0.0), (40.0, 0.0))
        a = unfold._tab_polygon(poly, seg)
        b = unfold._tab_polygon(poly, seg, base_scale=1.0)
        self.assertTrue(a.equals(b))

    def test_extreme_scale_still_respects_min_edge(self):
        poly = Polygon([(0, 0), (50, 0), (50, 50), (0, 50)])
        seg = ((10.0, 0.0), (13.0, 0.0))
        self.assertIsNone(unfold._tab_polygon(poly, seg, base_scale=0.5))


class OwnFacetGrazeTest(unittest.TestCase):
    """Regression for two real teardrop tabs whose bodies grazed the
    next pass of their own winding strip facet with (near-)zero overlap
    area: the cut line still slices the surface, so the tab must be
    rejected at full base and only the shrunk variants may survive."""

    def setUp(self):
        # U-shaped strip: legs x [0,14] and [19,40], 5 mm slot between
        self.strip = Polygon([(0, 0), (40, 0), (40, 20), (19, 20),
                              (19, 4), (14, 4), (14, 20), (0, 20)])
        self.seg = ((14.0, 20.0), (14.0, 4.0))  # slot edge of left leg

    def test_full_base_grazing_the_other_pass_is_rejected(self):
        # the depth-5 tab reaches exactly to x=19, the other pass's
        # boundary: zero-area graze, but the cut line touches
        tab = unfold._tab_polygon(self.strip, self.seg)
        self.assertIsNone(tab)

    def test_shrunk_base_keeps_clearance_and_fits(self):
        # the 50 % base (depth 2.8) ends at x=16.8: 2.2 mm clear of the
        # other pass -> the ladder's shrink rung rescues the tab
        tab = unfold._tab_polygon(self.strip, self.seg, base_scale=0.5)
        self.assertIsNotNone(tab)
        self.assertGreaterEqual(
            tab.distance(Polygon([(19, 4), (40, 4), (40, 20), (19, 20)])),
            unfold.TAB_CLEARANCE)


class TabFitsTest(unittest.TestCase):
    def setUp(self):
        self.net = build_net([(0, 0, 30, 30), (0, -3, 30, 0)])

    def test_free_tab_fits(self):
        # 5 mm below the foreign facet: well above the 1.0 mm clearance
        tab = Polygon([(5, -10), (25, -10), (23, -15), (7, -15)])
        self.assertTrue(unfold._tab_fits(self.net, tab, 0, []))

    def test_tab_within_clearance_of_a_foreign_facet_fails(self):
        # only 0.5 mm below facet 1's bottom edge (y = -3): below the
        # kerf clearance even though the overlap area is zero
        tab = Polygon([(5, -3.5), (25, -3.5), (23, -8), (7, -8)])
        self.assertFalse(unfold._tab_fits(self.net, tab, 0, []))

    def test_tab_overlapping_a_foreign_facet_fails(self):
        tab = Polygon([(5, -2.5), (25, -2.5), (23, -8), (7, -8)])
        self.assertFalse(unfold._tab_fits(self.net, tab, 0, []))

    def test_tab_overlapping_a_placed_tab_fails(self):
        tab = Polygon([(5, -10), (25, -10), (23, -15), (7, -15)])
        other = Polygon([(5, -10), (25, -10), (23, -13), (7, -13)])
        self.assertFalse(
            unfold._tab_fits(self.net, tab, 0, [(other, other.bounds)]))

    def test_point_touching_tabs_count_as_collision(self):
        # kerf rule: even a zero-area corner touch fuses the cut lines
        tab = Polygon([(5, -10), (25, -10), (23, -15), (7, -15)])
        corner = Polygon([(25, -10), (30, -10), (30, -15), (25, -15)])
        self.assertFalse(
            unfold._tab_fits(self.net, tab, 0, [(corner, corner.bounds)]))


class TabLadderTest(unittest.TestCase):
    def test_colliding_tab_moves_to_the_other_side(self):
        # facet 0 sits on the edge, facet 1 directly below it: the tab
        # on the lower-numbered side (facet 0) would grow straight into
        # facet 1, so the ladder must move it to facet 1's side, where
        # it grows away from everything
        facets = [_FakeFacet(0), _FakeFacet(1, dy=-3.0)]
        boxes = [(0, 0, 30, 30), (0, -3, 30, 0)]
        net = run_pass(facets, boxes, [(0, 1, 0, 1)])
        self.assertEqual(len(net.tabs), 1)
        self.assertEqual(net.tabs[0][0], 1)  # attached to facet 1 now

    def test_tab_on_both_sides_blocked_is_dropped_but_edge_stays_numbered(
            self):
        # facet 1 swallows the whole tab region below the edge, so the
        # facet-0 tab collides with it and the facet-1 tab would reach
        # back into its own facet -> no tab at all, but the edge keeps
        # its number on both sides (the glue pair stays in the guide)
        facets = [_FakeFacet(0), _FakeFacet(1, dy=-3.0)]
        boxes = [(0, 0, 30, 30), (0, -8, 30, 0)]
        net = run_pass(facets, boxes, [(0, 1, 0, 1)])
        self.assertEqual(net.tabs, [])
        self.assertEqual(
            sorted(num for _f, _s, num, _p, _a, _sz in net.edge_numbers),
            [1, 1])
        self.assertEqual(net.omitted_numbers, 0)

    def test_second_tab_on_the_same_edge_shrinks_or_moves(self):
        # two cuts sharing one world edge: the first tab takes the
        # facet-0 side, the second must not duplicate it - it has to
        # find a free spot via the ladder (other side here)
        facets = [_FakeFacet(0), _FakeFacet(1, dy=-3.0),
                  _FakeFacet(2, dy=-30.0)]
        boxes = [(0, 0, 30, 30), (0, -3, 30, 0), (0, -30, 30, -27)]
        net = run_pass(facets, boxes, [(0, 1, 0, 1), (0, 2, 0, 1)])
        self.assertEqual([t[0] for t in net.tabs], [1, 2])
        # both pairs carry their number ON the tab (Pepakura style):
        # only the two partner edges keep an edge number
        self.assertEqual(len(net.edge_numbers), 2)

    def test_no_tab_tab_overlap_on_a_densely_cut_net(self):
        # repeated identical cuts: every placed tab pair must stay clear
        facets = [_FakeFacet(0), _FakeFacet(1, dy=-3.0)]
        boxes = [(0, 0, 30, 30), (0, -3, 30, 0)]
        net = run_pass(facets, boxes, [(0, 1, 0, 1)] * 6)
        tabs = [t[1] for t in net.tabs]
        for i in range(len(tabs)):
            for j in range(i + 1, len(tabs)):
                self.assertLessEqual(tabs[i].intersection(tabs[j]).area,
                                     unfold._TAB_COLLISION_AREA,
                                     f"tabs {i} and {j} overlap")


if __name__ == "__main__":
    unittest.main()
