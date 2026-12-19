#!/usr/bin/env python3
"""Unit tests for the inward-tab rule.

A glue tab may never point back into its own net: a tab whose body
lies inside the net's outline (enclosed channel or hole of a
doubled-back net) or whose direction re-enters the net fill within
_TAB_INWARD_RANGE would be cut as an island inside the cut-out
surface outline - the kerf clearance alone does not make such a tab
laserable. The placement ladder rejects those candidates (other side,
shrunk base, drop).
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


def run_pass(polys: dict[int, Polygon], offsets: list[tuple[float, float]],
             cuts: list) -> unfold.Net:
    """Run add_tabs_and_numbers on a synthetic single-net world.

    polys maps facet id -> polygon in the net frame; offsets place the
    shared world edge (0,0)-(10,0) onto each facet's boundary section
    via the facet's local2d. cuts are (ida, idb, vi, vj) pairs against
    vertices [(0, 0, 0), (10, 0, 0)].
    """
    net = unfold.Net()
    for i, poly in polys.items():
        net.facets.append(i)
        net.polys[i] = poly
        net.placement[i] = (np.eye(2), np.zeros(2))
    facets = [_FakeFacet(i, *offsets[i]) for i in polys]
    nets = [net]
    vertices = np.array([[0.0, 0.0, 0.0], [10.0, 0.0, 0.0]])
    unfold.add_tabs_and_numbers(nets, facets, cuts, vertices,
                                net_labels_mode="none",
                                orient_marks_mode="none")
    return net


def u_slot(slot_far: float) -> Polygon:
    """Facet with a slot y in (8, slot_far), x in (30, 40), open at
    the right edge; the lower slot wall runs (30,8)-(40,8)."""
    return Polygon([(0, 0), (40, 0), (40, 8), (30, 8), (30, slot_far),
                    (40, slot_far), (40, 25), (0, 25)])


class TabInwardDirectTest(unittest.TestCase):
    """Direct probes of _tab_inward on hand-built geometry."""

    @staticmethod
    def _footprint(net):
        return unfold._net_footprint(net)

    def test_plain_outward_tab_is_not_inward(self):
        net = unfold.Net()
        net.facets.append(0)
        net.polys[0] = Polygon([(0, 0), (50, 0), (50, 50), (0, 50)])
        net.placement[0] = (np.eye(2), np.zeros(2))
        seg = ((10.0, 0.0), (40.0, 0.0))
        tab = unfold._tab_polygon(net.polys[0], seg)
        self.assertIsNotNone(tab)
        self.assertFalse(unfold._tab_inward(tab, seg, self._footprint(net)))

    def test_tab_pointing_across_a_narrow_slot_is_inward(self):
        # 5 mm wide slot: a tab pointing up from the lower wall
        # re-enters the fill at the upper wall after 5 mm < 8 mm
        poly = u_slot(13.0)
        net = unfold.Net()
        net.facets.append(0)
        net.polys[0] = poly
        net.placement[0] = (np.eye(2), np.zeros(2))
        seg = ((30.0, 8.0), (40.0, 8.0))
        tab = unfold._tab_polygon(poly, seg)
        self.assertIsNotNone(tab)
        self.assertTrue(unfold._tab_inward(tab, seg, self._footprint(net)))

    def test_tab_pointing_across_a_wide_slot_is_fine(self):
        # 12 mm wide slot: the ray exits the inward range (8 mm)
        # before reaching the opposite wall -> outward enough
        poly = u_slot(20.0)
        net = unfold.Net()
        net.facets.append(0)
        net.polys[0] = poly
        net.placement[0] = (np.eye(2), np.zeros(2))
        seg = ((30.0, 8.0), (40.0, 8.0))
        tab = unfold._tab_polygon(poly, seg)
        self.assertIsNotNone(tab)
        self.assertFalse(unfold._tab_inward(tab, seg, self._footprint(net)))

    def test_tab_protruding_into_a_hole_is_inward(self):
        # facet with an interior ring (real hole): a tab attached to
        # the hole boundary grows INTO the hole - inside the outline
        poly = Polygon([(0, 0), (50, 0), (50, 50), (0, 50)],
                       holes=[[(20, 20), (35, 20), (35, 35),
                               (20, 35)]])
        net = unfold.Net()
        net.facets.append(0)
        net.polys[0] = poly
        net.placement[0] = (np.eye(2), np.zeros(2))
        seg = ((22.0, 20.0), (33.0, 20.0))
        tab = unfold._tab_polygon(poly, seg)
        self.assertIsNotNone(tab)
        self.assertTrue(unfold._tab_inward(tab, seg, self._footprint(net)))

    def test_footprint_filling_removes_interior_rings(self):
        poly = Polygon([(0, 0), (50, 0), (50, 50), (0, 50)],
                       holes=[[(20, 20), (35, 20), (35, 35),
                               (20, 35)]])
        net = unfold.Net()
        net.facets.append(0)
        net.polys[0] = poly
        net.placement[0] = (np.eye(2), np.zeros(2))
        foot, filled, _pf, _pff = self._footprint(net)
        self.assertEqual(len(foot.interiors), 1)
        self.assertEqual(len(filled.interiors), 0)


class TabInwardLadderTest(unittest.TestCase):
    """Integration: the ladder must reject inward candidates."""

    def test_blocked_pair_in_a_narrow_slot_gets_no_tab(self):
        # two facets forming a 5 mm slot; the cut pair maps the world
        # edge onto BOTH slot walls, so tabs on both sides point into
        # the slot -> every ladder step is rejected -> no tab, but the
        # edge keeps its number (glue pair stays in the guide)
        lower = u_slot(13.0)
        upper = Polygon([(30, 13), (40, 13), (40, 25), (30, 25)])
        net = run_pass({0: lower, 1: upper},
                       [(30.0, 8.0), (30.0, 13.0)], [(0, 1, 0, 1)])
        self.assertEqual(len(net.tabs), 0)
        # the number is printed on BOTH sides of the pair (by design)
        self.assertEqual([n for _f, _s, n, *_rest in net.edge_numbers],
                         [1, 1])

    def test_pair_across_a_wide_slot_keeps_its_tab(self):
        # 12 mm slot: not inward, the tab is placed on the lower side
        lower = u_slot(20.0)
        upper = Polygon([(30, 20), (40, 20), (40, 32), (30, 32)])
        net = run_pass({0: lower, 1: upper},
                       [(30.0, 8.0), (30.0, 20.0)], [(0, 1, 0, 1)])
        self.assertEqual(len(net.tabs), 1)
        self.assertEqual(net.tabs[0][0], 0)  # lower facet id wins
        self.assertEqual(net.tabs[0][3], 1)

class BlockedPairSplitTest(unittest.TestCase):
    """_split_for_blocked_pair demotes the fold nearest the blocked
    pair and carves one side off as a new net."""

    def test_split_demotes_the_nearest_fold_and_separates_the_pair(self):
        # two facets forming a 5 mm slot; the fold tree connects them
        # along the slot mouth (30,13)-(40,13), the blocked glue pair
        # is the lower slot wall (30,8)-(40,8)
        lower = u_slot(13.0)
        upper = Polygon([(30, 13), (40, 13), (40, 25), (30, 25)])
        net = unfold.Net()
        net.facets = [0, 1]
        net.polys[0] = lower
        net.polys[1] = upper
        net.placement[0] = (np.eye(2), np.zeros(2))
        net.placement[1] = (np.eye(2), np.zeros(2))
        folds = [(0, 1, 2, 3)]   # world edge (30,13)-(40,13)
        cuts = []
        vertices = np.array([[0, 0, 0], [10, 0, 0], [30, 13, 0],
                             [40, 13, 0]])
        new_net = unfold._split_for_blocked_pair(
            net, 0, 1, ((30.0, 8.0), (40.0, 8.0)),
            [_FakeFacet(0), _FakeFacet(1)], folds, cuts, vertices)
        self.assertIsNotNone(new_net)
        # the fold became a cut pair, the net was split 1 + 1 and both
        # halves keep facets with valid placement
        self.assertEqual(len(folds), 0)
        self.assertEqual(len(cuts), 1)
        self.assertEqual(sorted(net.facets + new_net.facets), [0, 1])
        self.assertTrue(net.facets and new_net.facets)
        self.assertEqual(set(net.polys) == set(net.facets),
                         set(new_net.polys) == set(new_net.facets))

    def test_split_returns_none_for_cross_net_pairs(self):
        # ida's facet is not part of the net at all -> no fold path
        lower = u_slot(13.0)
        net = unfold.Net()
        net.facets = [0]
        net.polys[0] = lower
        net.placement[0] = (np.eye(2), np.zeros(2))
        folds = []
        cuts = []
        vertices = np.array([[0, 0, 0], [10, 0, 0]])
        self.assertIsNone(unfold._split_for_blocked_pair(
            net, 0, 7, ((30.0, 8.0), (40.0, 8.0)),
            [_FakeFacet(0), _FakeFacet(7)], folds, cuts, vertices))


if __name__ == "__main__":
    unittest.main()
