#!/usr/bin/env python3
"""Unit tests for the unified annotation pass (add_tabs_and_numbers).

The engine places every net's name/orientation tag FIRST and the edge
numbers after it, all against one shared collision registry, with a
1.5 mm font readability floor, leader lines for outside numbers and
graceful omission when no clear spot exists."""
import sys
import unittest
from pathlib import Path

import numpy as np
from shapely.geometry import Point, Polygon

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO))

import unfold


class _FakeFacet:
    """Duck-typed Facet: the annotator pass only calls local2d()."""

    def __init__(self, fid: int):
        self.fid = fid

    def local2d(self, pts) -> np.ndarray:
        return np.asarray(pts, dtype=float)[:, :2]


def build_net(boxes: list[tuple[float, float, float, float]]) -> unfold.Net:
    """One net from axis-aligned facet rectangles (identity placement)."""
    net = unfold.Net()
    for i, (x0, y0, x1, y1) in enumerate(boxes):
        net.facets.append(i)
        net.polys[i] = Polygon([(x0, y0), (x1, y0), (x1, y1), (x0, y1)])
        net.placement[i] = (np.eye(2), np.zeros(2))
    return net


def run_pass(boxes, cuts, edge_len: float = 10.0, **kw) -> unfold.Net:
    """Run add_tabs_and_numbers on a fresh world; return the net.

    cuts are (ida, idb, vi, vj) with vertices [[0, 0, 0], [L, 0, 0]]:
    vi/vj = 0/1 gives a straight L mm edge at y = 0 in the net frame.
    edge_len defaults to 10 mm (a tab fits); pass < TAB_MIN_EDGE to
    get a tabless pair (pure edge-number fallback).
    """
    facet_list = [_FakeFacet(i) for i in range(len(boxes))]
    nets = [build_net(boxes)]
    vertices = np.array([[0.0, 0.0, 0.0], [float(edge_len), 0.0, 0.0]])
    unfold.add_tabs_and_numbers(nets, facet_list, cuts, vertices, **kw)
    return nets[0]


def box_of(net, number: int) -> np.ndarray:
    for _fid, _seg, num, pos, angle, size in net.edge_numbers:
        if num == number:
            return unfold._label_box(np.asarray(pos, dtype=float),
                                     angle, number, size)
    raise AssertionError(f"number {number} not placed")


class EdgeNumberSizeTest(unittest.TestCase):
    def test_edge_numbers_use_one_uniform_size(self):
        """Edge numbers get ONE global size (EDGE_NUMBER_SIZE, floor
        shrink as last resort). Per-edge size optimization made
        equal-length edges alternate between 2.5 and 1.75 mm - visually
        random jumping along a row of edges."""
        net = run_pass([(0, 0, 60, 60), (0, -60, 60, 0)],
                       [(0, 1, 0, 1)], edge_len=3.0)
        sizes = [size for _f, _s, _n, _p, _a, size in net.edge_numbers]
        self.assertTrue(sizes)
        for size in sizes:
            self.assertIn(size,
                          (unfold.EDGE_NUMBER_SIZE, unfold._MIN_LABEL_SIZE))
        self.assertIn(unfold.EDGE_NUMBER_SIZE, sizes)


class UnifiedRegistryTest(unittest.TestCase):
    def test_tag_is_reserved_before_the_numbers(self):
        # numbers must keep clear of the tag block (the tag wins: it is
        # one big block, the numbers are small and movable)
        # two facets: the cut pair then has a real partner edge on
        # the second facet (a single-facet self cut would put the
        # number on its tab and leave no edge number at all)
        net = run_pass([(0, 0, 60, 60), (0, -60, 60, 0)], [(0, 1, 0, 1)])
        self.assertIsNotNone(net.tag)
        tx, ty, size, name_text, _side, _ni, _mi = net.tag
        total_w, half_h, *_ = unfold._tag_metrics(name_text, "OUTSIDE",
                                                  size)
        tag_box = np.array([[tx - total_w / 2, ty - half_h],
                            [tx + total_w / 2, ty - half_h],
                            [tx + total_w / 2, ty + half_h],
                            [tx - total_w / 2, ty + half_h]])
        self.assertEqual(len(net.edge_numbers), 2)  # both sides
        for _fid, _seg, num, pos, angle, size in net.edge_numbers:
            box = unfold._label_box(np.asarray(pos, dtype=float),
                                    angle, num, size)
            self.assertFalse(unfold._boxes_overlap(tag_box, box),
                             f"number {num} overlaps the tag block")

    def test_names_are_always_assigned(self):
        net = run_pass([(0, 0, 40, 40)], [(0, 0, 0, 1)],
                       net_labels_mode="none", orient_marks_mode="none")
        self.assertEqual(net.name, "NET 01")
        self.assertIsNone(net.tag)

    def test_no_number_overlaps_another(self):
        # repeated cut edges: the shared registry must keep every pair
        # of number boxes apart even on a densely numbered net
        net = run_pass([(0, 0, 30, 30)], [(0, 0, 0, 1)] * 6)
        # 6 identical cut pairs want 12 labels around one 10 mm edge:
        # not every label finds a clear spot, so some are omitted -
        # but every PLACED label pair must stay clear. Pairs whose
        # number travels on their tab skip BOTH same-edge candidates
        # (degenerate self cut: both sides are the same edge)
        n_placed = len(net.edge_numbers)
        n_tabbed = sum(1 for t in net.tabs
                       if len(t) > 5 and t[5] is not None)
        self.assertLess(n_placed, 12)
        self.assertGreater(n_placed, 0)
        self.assertEqual(net.omitted_numbers,
                         12 - n_placed - 2 * n_tabbed)
        boxes = [unfold._label_box(np.asarray(pos, dtype=float), angle,
                                   number, size)
                 for _fid, _seg, number, pos, angle, size
                 in net.edge_numbers]
        for i in range(len(boxes)):
            for j in range(i + 1, len(boxes)):
                self.assertFalse(
                    unfold._boxes_overlap(boxes[i], boxes[j]),
                    f"label {i + 1} overlaps label {j + 1}")


class FontFloorTest(unittest.TestCase):
    def test_all_used_sizes_respect_the_floor(self):
        net = run_pass([(0, 0, 30, 30)], [(0, 0, 0, 1)] * 4)
        sizes = [t[5] for t in net.edge_numbers]
        self.assertTrue(sizes)
        for s in sizes:
            self.assertGreaterEqual(s, unfold._MIN_LABEL_SIZE)


def run_pass_with_near_blocker(boxes, cuts, edge_len: float = 10.0):
    """Run the annotator with a reserved box just below the edge.

    The blocker hugs the edge from below (y in [-0.45, -0.05]) across
    the full edge width, so an outside number cannot use the two
    nearest offsets (1.5/2.5 mm) nor slide out from under it, and (at
    the 2.0 mm label clearance) lands at the 4 mm offset - far enough
    from the edge that a leader line is actually needed (closer
    numbers already touch the edge)."""
    blocker = np.array([[-100.0, -0.45], [100.0, -0.45],
                        [100.0, -0.05], [-100.0, -0.05]])
    facet_list = [_FakeFacet(i) for i in range(len(boxes))]
    nets = [build_net(boxes)]
    vertices = np.array([[0.0, 0.0, 0.0], [float(edge_len), 0.0, 0.0]])
    real_place = unfold._place_label

    def place_with_blocker(poly, seg, number, size, placed, avoid=None,
                           blockers=None):
        return real_place(poly, seg, number, size,
                          [blocker] + list(placed), avoid, blockers)

    unfold._place_label = place_with_blocker
    try:
        unfold.add_tabs_and_numbers(nets, facet_list, cuts, vertices)
    finally:
        unfold._place_label = real_place
    return nets[0]


class LeaderLineTest(unittest.TestCase):
    def test_outside_number_gets_a_leader_line(self):
        # sliver facet: the number cannot fit inside, so it moves
        # outside and (default) gets a leader line pointing at the
        # point of its own edge nearest the digits
        # 3 mm edge: below TAB_MIN_EDGE, so the pair stays tabless
        # and the number must fall back outside its sliver facet
        net = run_pass_with_near_blocker([(0, 0, 50, 0.4)], [(0, 0, 0, 1)],
                                         edge_len=3.0)
        self.assertTrue(net.edge_numbers)
        self.assertTrue(net.leaders)
        (_fx, _fy), (_mx, my) = net.leaders[0]
        # the far end sits on the edge (the bottom edge lies at y = 0)
        self.assertAlmostEqual(my, 0.0, places=6)

    def test_no_leader_lines_when_switched_off(self):
        net = run_pass([(0, 0, 50, 0.4)], [(0, 0, 0, 1)],
                       edge_len=3.0, leader_lines=False)
        self.assertTrue(net.edge_numbers)
        self.assertEqual(net.leaders, [])

    def test_leader_start_helper_keeps_the_gap(self):
        # number slid along its edge, midpoint far to the left: the
        # start point must sit on the label box boundary + 1 mm gap
        pos, angle, number, size = (25.0, -1.5), 0.0, 686, 2.5
        target = (5.0, 0.0)
        start = unfold._leader_start(pos, angle, number, size, target)
        self.assertIsNotNone(start)
        box = Polygon(unfold._label_box(np.asarray(pos), angle,
                                        number, size))
        sx, sy = start
        for corner in box.exterior.coords:
            self.assertGreaterEqual(
                float(np.linalg.norm(np.array([sx, sy])
                                     - np.array(corner))), 1.0 - 1e-6,
                "leader start closer than the 1 mm gap")

    def test_leader_start_none_when_number_abuts_the_edge(self):
        # the label box (half width 1.5 at full size) already reaches
        # the edge midpoint 1.5 mm away: a leader would be pointless
        self.assertIsNone(unfold._leader_start(
            (5.0, -1.5), 0.0, 1, 2.5, (5.0, 0.0)))

    def test_recorded_leaders_start_outside_all_digits(self):
        net = run_pass_with_near_blocker([(0, 0, 50, 0.4)],
                                         [(0, 0, 0, 1)] * 2, edge_len=3.0)
        self.assertTrue(net.leaders)
        boxes = [Polygon(unfold._label_box(np.asarray(pos, dtype=float),
                                           angle, number, size))
                 for _fid, _seg, number, pos, angle, size
                 in net.edge_numbers]
        for (fx, fy), _mid in net.leaders:
            for box in boxes:
                self.assertFalse(box.covers(Point([fx, fy])),
                                 "leader starts inside the digits")

    def test_inside_number_gets_no_leader(self):
        net = run_pass([(0, 0, 60, 60)], [(0, 0, 0, 1)], edge_len=3.0)
        inside, outside = [], []
        for fid, _seg, number, pos, angle, size in net.edge_numbers:
            box = Polygon(unfold._label_box(np.asarray(pos), angle,
                                            number, size))
            (inside if net.polys[fid].covers(box) else outside).append(number)
        self.assertTrue(inside, "expected at least one number inside the facet")
        # every recorded leader belongs to an OUTSIDE number (an inside
        # number never needs one); on this plain world none gets dropped
        self.assertEqual(len(net.leaders), len(outside))

    def test_later_number_on_a_leader_path_drops_the_line(self):
        # regression: a number placed AFTER an outside label knows
        # boxes, not lines, and can land on the leader's path - the
        # line must be skipped instead of running through the digits
        nets = [build_net([(0, 0, 50, 0.4)])]
        facet_list = [_FakeFacet(0)]
        vertices = np.array([[0.0, 0.0, 0.0], [3.0, 0.0, 0.0]])
        real_place = unfold._place_label

        def forced_place(_poly, seg, number, _size, _placed, avoid=None,
                         blockers=None):
            # number 1 far from the edge (its leader drops from
            # y = -1.5 to its edge anchor), number 2 right on that path
            if number == 1:
                return (5.0, -4.0), 0.0, 2.5, True
            return (5.0, -0.5), 0.0, 2.5, True

        unfold._place_label = forced_place
        try:
            unfold.add_tabs_and_numbers(
                nets, facet_list, [(0, 0, 0, 1)] * 2, vertices)
        finally:
            unfold._place_label = real_place
        self.assertEqual({t[2] for t in nets[0].edge_numbers}, {1, 2})
        self.assertEqual(nets[0].leaders, [],
                         "leader must not run through other digits")


class OmissionTest(unittest.TestCase):
    def test_blocked_number_is_omitted_not_overlapped(self):
        # a sliver facet whose outside fallback is fully blocked by an
        # already reserved annotation: the number must be omitted
        # (never printed overlapping something else)
        facets = [_FakeFacet(0)]
        nets = [build_net([(0, 0, 50, 0.4)])]
        net = nets[0]
        # block the fallback tier with a huge reserved box: emulate an
        # annotation that already occupies every outside candidate (the
        # annotation pass is idempotent and resets its state, so the
        # blocker is injected through the monkeypatched placer)
        huge = np.array([[-1000.0, -1000.0], [1000.0, -1000.0],
                         [1000.0, 1000.0], [-1000.0, 1000.0]])
        vertices = np.array([[0.0, 0.0, 0.0], [3.0, 0.0, 0.0]])
        real_place = unfold._place_label

        def place_with_blocker(poly, seg, number, size, placed, avoid=None,
                               blockers=None):
            return real_place(poly, seg, number, size,
                              [huge] + list(placed), avoid, blockers)

        unfold._place_label = place_with_blocker
        try:
            unfold.add_tabs_and_numbers(nets, facets, [(0, 0, 0, 1)],
                                        vertices)
        finally:
            unfold._place_label = real_place
        # every candidate was blocked: the pair is omitted entirely
        self.assertEqual([t[2] for t in net.edge_numbers], [])
        self.assertEqual(net.omitted_numbers, 2)


if __name__ == "__main__":
    unittest.main()
