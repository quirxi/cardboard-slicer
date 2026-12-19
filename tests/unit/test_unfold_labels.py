#!/usr/bin/env python3
"""Unit tests for the unfold label machinery (_place_label & friends)."""
import sys
import unittest
from pathlib import Path

import numpy as np
from shapely.geometry import Polygon

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO))

import unfold


class LabelBoxTest(unittest.TestCase):
    def test_box_is_a_valid_simple_polygon(self):
        box = unfold._label_box(np.array([10.0, 10.0]), 30.0, 7, 2.5)
        poly = Polygon(box)
        self.assertTrue(poly.is_valid)
        # ring order: a closed ring of 4 corners has 5 coords
        self.assertEqual(len(poly.exterior.coords), 5)
        self.assertGreater(poly.area, 0.0)

    def test_box_grows_with_digits(self):
        short = Polygon(unfold._label_box(np.array([0.0, 0.0]), 0.0, 1, 2.5))
        long_ = Polygon(unfold._label_box(np.array([0.0, 0.0]), 0.0, 123, 2.5))
        self.assertGreater(long_.area, short.area)


class LabelAngleTest(unittest.TestCase):
    def test_horizontal_is_zero(self):
        self.assertAlmostEqual(unfold._label_angle(((0, 0), (10, 0))), 0.0)

    def test_normalized_to_reading_direction(self):
        # steep up-right reads left-to-right (45 deg) ...
        self.assertAlmostEqual(unfold._label_angle(((0, 0), (10, 10))), 45.0)
        # ... down-right is flipped to read left-to-right (-45 deg)
        self.assertAlmostEqual(unfold._label_angle(((0, 0), (10, -10))), -45.0)
        # 135 deg is flipped into -90..90 range
        a = unfold._label_angle(((0, 0), (0, 10)))
        self.assertTrue(-90.0 <= a < 90.0)


class BoxesOverlapTest(unittest.TestCase):
    def test_far_boxes_do_not_overlap(self):
        a = unfold._label_box(np.array([0.0, 0.0]), 0.0, 1, 2.5)
        b = unfold._label_box(np.array([100.0, 100.0]), 0.0, 1, 2.5)
        self.assertFalse(unfold._boxes_overlap(a, b))

    def test_close_boxes_overlap(self):
        a = unfold._label_box(np.array([0.0, 0.0]), 0.0, 1, 2.5)
        b = unfold._label_box(np.array([0.1, 0.0]), 0.0, 1, 2.5)
        self.assertTrue(unfold._boxes_overlap(a, b))

    def test_rotated_boxes(self):
        a = unfold._label_box(np.array([0.0, 0.0]), 90.0, 1, 2.5)
        b = unfold._label_box(np.array([0.0, 50.0]), 0.0, 1, 2.5)
        self.assertFalse(unfold._boxes_overlap(a, b))


class EdgeGapTest(unittest.TestCase):
    def test_box_edge_keeps_a_constant_gap_to_the_edge(self):
        """The placement gap is measured from the label BOX edge, not
        the box centre: every number of a given size keeps the same
        visible distance to its cut line (the old fixed centre offsets
        made the visual gap jump between 0 and 1+ mm on equal edges)."""
        from shapely.geometry import LineString
        square = Polygon([(0, 0), (40, 0), (40, 40), (0, 40)])
        seg = ((5, 0), (35, 0))
        for size in (unfold.EDGE_NUMBER_SIZE, 2.5):
            pos, angle, s, _out = unfold._place_label(
                square, seg, 7, size, [])
            box = Polygon(unfold._label_box(np.asarray(pos), angle, 7, s))
            self.assertAlmostEqual(
                box.distance(LineString(seg)),
                unfold._LABEL_EDGE_GAPS[0], places=6)


class PlaceLabelTest(unittest.TestCase):
    def test_number_is_placed_inside_the_facet(self):
        square = Polygon([(0, 0), (40, 0), (40, 40), (0, 40)])
        pos, angle, size, _out = unfold._place_label(
            square, ((5, 0), (35, 0)), 7, 2.5, [])
        box = Polygon(unfold._label_box(np.asarray(pos), angle, 7, size))
        # hard constraint: the label never leaves its own facet
        self.assertTrue(square.contains(box))
        self.assertEqual(size, 2.5)

    def test_second_number_does_not_overlap_the_first(self):
        square = Polygon([(0, 0), (40, 0), (40, 40), (0, 40)])
        pos1, angle1, size1, _out1 = unfold._place_label(
            square, ((5, 0), (35, 0)), 1, 2.5, [])
        placed = [unfold._label_box(np.asarray(pos1), angle1, 1, size1)]
        pos2, angle2, size2, _out2 = unfold._place_label(
            square, ((5, 40), (35, 40)), 2, 2.5, placed)
        self.assertFalse(
            unfold._boxes_overlap(placed[0],
                                  unfold._label_box(np.asarray(pos2),
                                                    angle2, 2, size2)))

    def test_sliver_facet_falls_back_outside(self):
        sliver = Polygon([(0, 0), (50, 0), (50, 0.4), (0, 0.4)])
        pos, angle, size, out = unfold._place_label(
            sliver, ((10, 0), (40, 0)), 3, 2.5, [])
        box = Polygon(unfold._label_box(np.asarray(pos), angle, 3, size))
        # no inward room: the label must have moved outside the facet
        self.assertFalse(sliver.contains(box))
        self.assertTrue(out)

    def test_shrinks_before_leaving_the_facet(self):
        # a 2.8 mm tall strip cannot hold the full-size font (the label
        # box is 3.0 mm tall), but the 0.7 step (1.75 mm) fits - and the
        # floor keeps that step legal (the old 50 % font at 1.25 mm no
        # longer is)
        strip = Polygon([(0, 0), (50, 0), (50, 2.8), (0, 2.8)])
        pos, angle, size, out = unfold._place_label(
            strip, ((5, 0), (45, 0)), 4, 2.5, [])
        box = Polygon(unfold._label_box(np.asarray(pos), angle, 4, size))
        self.assertTrue(strip.contains(box))
        self.assertFalse(out)
        self.assertLess(size, 2.5)
        self.assertGreaterEqual(size, unfold._MIN_LABEL_SIZE)

    def test_outside_fallback_prefers_spots_clear_of_fold_lines(self):
        # a sliver facet always falls back outside; without avoidance
        # geometry the first outside spot (crossing the fold line just
        # below the edge) wins - with the fold line passed via `avoid`,
        # the placement must land on a spot that keeps it clear
        from shapely.geometry import LineString
        sliver = Polygon([(0, 0), (50, 0), (50, 0.4), (0, 0.4)])
        fold = LineString([(-10, -2.0), (60, -2.0)])
        pos_naive, angle_naive, size_naive, _out_n = unfold._place_label(
            sliver, ((10, 0), (40, 0)), 3, 2.5, [])
        naive_box = Polygon(unfold._label_box(
            np.asarray(pos_naive), angle_naive, 3, size_naive))
        self.assertTrue(naive_box.intersects(fold))
        pos, angle, size, _out = unfold._place_label(
            sliver, ((10, 0), (40, 0)), 3, 2.5, [], [fold])
        box = Polygon(unfold._label_box(np.asarray(pos), angle, 3, size))
        self.assertFalse(box.intersects(fold))

    def test_returns_none_when_nothing_fits(self):
        # avoid geometry that blocks every outside spot: no clear spot
        # exists, so the placement gives up (None) and the caller omits
        # the number - an omitted number beats an overlapping one
        sliver = Polygon([(0, 0), (50, 0), (50, 0.4), (0, 0.4)])
        blocker = Polygon([(-100, -100), (100, -100), (100, 1.0),
                           (-100, 1.0)])
        # a huge already-placed annotation collides with every outside
        # spot the permissive tier could pick
        huge = np.array([[-1000.0, -1000.0], [1000.0, -1000.0],
                         [1000.0, 1000.0], [-1000.0, 1000.0]])
        self.assertIsNone(unfold._place_label(
            sliver, ((10, 0), (40, 0)), 3, 2.5, [huge], [blocker]))

    def test_font_never_shrinks_below_the_readability_floor(self):
        # the smallest strip that accepted the old 50 % font (1.25 mm)
        # is too small now: the floor is 1.5 mm, so either a font of at
        # least 1.5 mm fits inside or the label moves outside
        strip = Polygon([(0, 0), (50, 0), (50, 1.3), (0, 1.3)])
        pos, angle, size, out = unfold._place_label(
            strip, ((5, 0), (45, 0)), 4, 2.5, [])
        if not out:
            self.assertGreaterEqual(size, unfold._MIN_LABEL_SIZE)
        self.assertTrue(out)


if __name__ == "__main__":
    unittest.main()
