#!/usr/bin/env python3
"""Unit tests for the unfold sheet layouts (shelf + nested)."""
import sys
import unittest
from pathlib import Path

from shapely.affinity import translate
from shapely.geometry import Polygon

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO))

import unfold


def make_net(x0, y0, x1, y1):
    """A minimal fake net: one rectangular facet, no tabs, no labels."""
    net = unfold.Net()
    net.polys[0] = Polygon([(x0, y0), (x1, y0), (x1, y1), (x0, y1)])
    return net


class ShelfLayoutTest(unittest.TestCase):
    def test_row_filling_and_sheet_wrap(self):
        nets = [make_net(0, 0, 20, 10),    # (5, 5) on sheet 1
                make_net(0, 0, 20, 10),    # (30, 5) on sheet 1
                make_net(0, 0, 90, 20),    # wraps to row 2: (5, 20)
                make_net(0, 0, 90, 40)]    # too tall: sheet 2
        sheets = unfold.layout_nets(nets, 100.0, 50.0, 5.0)
        self.assertEqual(len(sheets), 2)
        self.assertEqual(len(sheets[0]), 3)
        self.assertEqual(len(sheets[1]), 1)
        self.assertEqual(sheets[0][0][1], (5.0, 5.0, 0.0))
        self.assertEqual(sheets[0][1][1], (30.0, 5.0, 0.0))
        self.assertEqual(sheets[0][2][1], (5.0, 20.0, 0.0))
        self.assertEqual(sheets[1][0][1], (5.0, 5.0, 0.0))

    def test_every_placement_keeps_the_margin(self):
        nets = [make_net(0, 0, 30, 30), make_net(0, 0, 10, 10)]
        sheets = unfold.layout_nets(nets, 100.0, 100.0, 5.0)
        for sheet in sheets:
            for _net, (dx, dy, rot) in sheet:
                self.assertGreaterEqual(dx, 5.0)
                self.assertGreaterEqual(dy, 5.0)
                self.assertEqual(rot, 0.0)  # the shelf never rotates


class NestedLayoutTest(unittest.TestCase):
    def test_placement_triples_and_no_cross_overlap(self):
        nets = [make_net(0, 0, 20, 10), make_net(0, 0, 20, 10)]
        sheets = unfold.layout_nets_nested(nets, 100.0, 100.0, 5.0)
        flat = [entry for sheet in sheets for entry in sheet]
        self.assertEqual(len(flat), 2)
        for _net, placement in flat:
            self.assertEqual(len(placement), 3)

        placed = []
        for net, (dx, dy, rot) in flat:
            poly = unfold.slicer.rotate_poly(unfold.net_outline(net), rot)
            placed.append(translate(poly, dx, dy))
        self.assertEqual(placed[0].intersection(placed[1]).area, 0.0)
        # everything stays on the sheet
        for poly in placed:
            minx, miny, maxx, maxy = poly.bounds
            self.assertGreaterEqual(minx, 5.0 - 1e-9)
            self.assertGreaterEqual(miny, 5.0 - 1e-9)
            self.assertLessEqual(maxx, 95.0 + 1e-9)
            self.assertLessEqual(maxy, 95.0 + 1e-9)

    def test_net_outline_covers_facet_and_labels(self):
        net = make_net(0, 0, 20, 10)
        outline = unfold.net_outline(net)
        self.assertTrue(outline.covers(net.polys[0]))
        # an outside label (box beyond the facet) joins the footprint
        net.edge_numbers.append(
            (0, ((0.0, 0.0), (10.0, 0.0)), 5, (5.0, -2.0), 0.0, 2.5))
        grown = unfold.net_outline(net)
        self.assertGreater(grown.area, outline.area)

    def test_net_outline_fills_holes(self):
        """The packer fills hollow interiors by design (the layering
        mode nests inner layers inside a hollow part's outer ring); a
        net footprint must not offer its hole as free packing space, or
        a whole other net lands inside this one."""
        ring = Polygon([(0, 0), (60, 0), (60, 60), (0, 60)],
                       [[(20, 20), (40, 20), (40, 40), (20, 40)]])
        net = unfold.Net()
        net.polys[0] = ring
        outline = unfold.net_outline(net)
        self.assertEqual(len(outline.interiors), 0)
        self.assertTrue(outline.covers(ring))

    def test_no_net_is_nested_inside_another_net(self):
        """A big annulus net and a small net share a sheet: the small
        net's footprint must never end up fully inside the big one
        (its hole is filled, so there is no free space to exploit)."""
        big = unfold.Net()
        big.polys[0] = Polygon([(0, 0), (60, 0), (60, 60), (0, 60)],
                               [[(20, 20), (40, 20), (40, 40), (20, 40)]])
        small = make_net(0, 0, 10, 10)
        sheets = unfold.layout_nets_nested([big, small], 100.0, 100.0, 5.0)
        placed = [translate(
            unfold.slicer.rotate_poly(unfold.net_outline(net), rot), dx, dy)
            for sheet in sheets
            for net, (dx, dy, rot) in sheet]
        self.assertEqual(len(placed), 2)
        for i, a in enumerate(placed):
            for j, b in enumerate(placed):
                if i != j:
                    self.assertFalse(a.contains(b))


if __name__ == "__main__":
    unittest.main()
