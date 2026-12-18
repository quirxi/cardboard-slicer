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
from shapely.geometry import Polygon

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


def run_pass(boxes, cuts, **kw) -> unfold.Net:
    """Run add_tabs_and_numbers on a fresh world; return the net.

    cuts are (ida, idb, vi, vj) with vertices [[0, 0, 0], [10, 0, 0]]:
    vi/vj = 0/1 gives a straight 10 mm edge at y = 0 in the net frame.
    """
    facet_list = [_FakeFacet(i) for i in range(len(boxes))]
    nets = [build_net(boxes)]
    vertices = np.array([[0.0, 0.0, 0.0], [10.0, 0.0, 0.0]])
    unfold.add_tabs_and_numbers(nets, facet_list, cuts, vertices, **kw)
    return nets[0]


def box_of(net, number: int) -> np.ndarray:
    for _fid, _seg, num, pos, angle, size in net.edge_numbers:
        if num == number:
            return unfold._label_box(np.asarray(pos, dtype=float),
                                     angle, number, size)
    raise AssertionError(f"number {number} not placed")


class UnifiedRegistryTest(unittest.TestCase):
    def test_tag_is_reserved_before_the_numbers(self):
        # numbers must keep clear of the tag block (the tag wins: it is
        # one big block, the numbers are small and movable)
        net = run_pass([(0, 0, 60, 60)], [(0, 0, 0, 1)])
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
        # but every PLACED label pair must stay clear
        n_placed = len(net.edge_numbers)
        self.assertLess(n_placed, 12)
        self.assertGreater(n_placed, 0)
        self.assertEqual(net.omitted_numbers, 12 - n_placed)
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


class LeaderLineTest(unittest.TestCase):
    def test_outside_number_gets_a_leader_line(self):
        # sliver facet: the number cannot fit inside, so it moves
        # outside and (default) gets a leader line to its edge midpoint
        net = run_pass([(0, 0, 50, 0.4)], [(0, 0, 0, 1)])
        self.assertTrue(net.edge_numbers)
        self.assertTrue(net.leaders)
        (_fx, _fy), (_mx, my) = net.leaders[0]
        # the far end sits on the edge (the bottom edge lies at y = 0)
        self.assertAlmostEqual(my, 0.0, places=6)

    def test_no_leader_lines_when_switched_off(self):
        net = run_pass([(0, 0, 50, 0.4)], [(0, 0, 0, 1)],
                       leader_lines=False)
        self.assertTrue(net.edge_numbers)
        self.assertEqual(net.leaders, [])

    def test_inside_number_gets_no_leader(self):
        net = run_pass([(0, 0, 60, 60)], [(0, 0, 0, 1)])
        for fid, _seg, number, pos, angle, size in net.edge_numbers:
            if net.polys[fid].covers(Polygon(
                    unfold._label_box(np.asarray(pos), angle,
                                      number, size))):
                self.assertEqual(net.leaders, [])
                return
        self.fail("expected at least one number inside the facet")


class OmissionTest(unittest.TestCase):
    def test_blocked_number_is_omitted_not_overlapped(self):
        # a sliver facet whose outside fallback is fully blocked by an
        # already reserved annotation: the number must be omitted
        # (never printed overlapping something else)
        facets = [_FakeFacet(0)]
        nets = [build_net([(0, 0, 50, 0.4)])]
        net = nets[0]
        # block the fallback tier with a huge reserved box: emulate an
        # annotation that already occupies every outside candidate
        huge = np.array([[-1000.0, -1000.0], [1000.0, -1000.0],
                         [1000.0, 1000.0], [-1000.0, 1000.0]])
        net.edge_numbers.append(
            (0, ((10.0, 0.0), (40.0, 0.0)), 99,
             (25.0, -1.5), 0.0, 2.5))
        vertices = np.array([[0.0, 0.0, 0.0], [10.0, 0.0, 0.0]])
        real_place = unfold._place_label

        def place_with_blocker(poly, seg, number, size, placed, avoid=None):
            return real_place(poly, seg, number, size,
                              [huge] + list(placed), avoid)

        unfold._place_label = place_with_blocker
        try:
            unfold.add_tabs_and_numbers(nets, facets, [(0, 0, 0, 1)],
                                        vertices)
        finally:
            unfold._place_label = real_place
        # the fake number 99 stays, the real pair was omitted
        self.assertEqual([t[2] for t in net.edge_numbers], [99])
        self.assertEqual(net.omitted_numbers, 2)


if __name__ == "__main__":
    unittest.main()
