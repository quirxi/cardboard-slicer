#!/usr/bin/env python3
"""Unit tests for the net name / orientation tag machinery."""
import sys
import unittest
from pathlib import Path

import numpy as np
from shapely.geometry import Polygon

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO))

import unfold


def make_net(boxes: list[tuple[float, float, float, float]]) -> unfold.Net:
    """Build a Net from axis-aligned rectangles (x0, y0, x1, y1)."""
    net = unfold.Net()
    for i, (x0, y0, x1, y1) in enumerate(boxes):
        net.facets.append(i)
        net.polys[i] = Polygon([(x0, y0), (x1, y0), (x1, y1), (x0, y1)])
    return net


class TagMetricsTest(unittest.TestCase):
    def test_only_name(self):
        total_w, _hh, name_cx, tri_cx, word_cx = unfold._tag_metrics(
            "NET 01", "", 2.0)
        # 6 characters at 0.7 * size
        self.assertAlmostEqual(total_w, 0.7 * 2.0 * 6)
        self.assertAlmostEqual(name_cx, 0.0)  # single element is centred
        self.assertEqual(tri_cx, 0.0)
        self.assertEqual(word_cx, 0.0)

    def test_name_and_side_word(self):
        total_w, _hh, name_cx, tri_cx, word_cx = unfold._tag_metrics(
            "NET 01", "OUTSIDE", 2.0)
        name_w = 0.7 * 2.0 * 6
        tri_w = unfold._TAG_TRI_W * 2.0
        word_w = 0.7 * 2.0 * len("OUTSIDE")
        gap = unfold._TAG_GAP * 2.0
        self.assertAlmostEqual(
            total_w, name_w + gap + tri_w + gap + word_w)
        # left to right: name < triangle < word
        self.assertLess(name_cx, tri_cx)
        self.assertLess(tri_cx, word_cx)
        # the block is centred on its anchor
        self.assertAlmostEqual(name_cx, -total_w / 2.0 + name_w / 2.0)

    def test_empty_elements(self):
        total_w, _hh, _ncx, _tcx, _wcx = unfold._tag_metrics("", "", 2.0)
        self.assertEqual(total_w, 0.0)


class AddNetTagsTest(unittest.TestCase):
    def test_names_are_always_assigned(self):
        nets = [make_net([(0, 0, 40, 40)]), make_net([(0, 0, 40, 40)])]
        unfold.add_net_tags(nets, "none", "none")
        self.assertEqual(nets[0].name, "NET 01")
        self.assertEqual(nets[1].name, "NET 02")
        # none/none: no tag at all
        self.assertIsNone(nets[0].tag)

    def test_tag_outside_mode(self):
        net = make_net([(0, 0, 60, 60)])
        unfold.add_net_tags([net], "outside", "outside")
        self.assertIsNotNone(net.tag)
        x, y, size, name_text, side_msgid, name_inside, mark_inside = net.tag
        self.assertEqual(name_text, "NET 01")
        self.assertEqual(side_msgid, "OUTSIDE")
        self.assertFalse(name_inside)
        self.assertFalse(mark_inside)
        # the tag block lies fully inside the facet polygon
        total_w, half_h, _n, _t, _w = unfold._tag_metrics(
            name_text, "OUTSIDE", size)
        box = Polygon([(x - total_w / 2, y - half_h),
                       (x + total_w / 2, y - half_h),
                       (x + total_w / 2, y + half_h),
                       (x - total_w / 2, y + half_h)])
        self.assertTrue(net.polys[0].contains(box))

    def test_tag_inside_mode_requests_mirroring(self):
        net = make_net([(0, 0, 60, 60)])
        unfold.add_net_tags([net], "inside", "inside")
        self.assertIsNotNone(net.tag)
        self.assertTrue(net.tag[5])   # name_inside
        self.assertTrue(net.tag[6])   # mark_inside
        self.assertEqual(net.tag[4], "INSIDE")

    def test_tag_avoids_edge_numbers(self):
        net = make_net([(0, 0, 60, 60)])
        # a number box right in the middle: the tag must move away
        net.edge_numbers.append((0, ((10, 10), (50, 10)), 1,
                                 (30.0, 12.0), 0.0, 2.5))
        unfold.add_net_tags([net], "outside", "outside")
        self.assertIsNotNone(net.tag)
        x, y = net.tag[0], net.tag[1]
        total_w, half_h, _n, _t, _w = unfold._tag_metrics(
            net.tag[3], net.tag[4], net.tag[2])
        tag_box = np.array([[x - total_w / 2, y - half_h],
                            [x + total_w / 2, y - half_h],
                            [x + total_w / 2, y + half_h],
                            [x - total_w / 2, y + half_h]])
        num_box = unfold._label_box(np.array([30.0, 12.0]), 0.0, 1, 2.5)
        self.assertFalse(unfold._boxes_overlap(tag_box, num_box))

    def test_graceful_skip_on_tiny_facet(self):
        net = make_net([(0, 0, 3, 3)])  # far too small for the tag block
        unfold.add_net_tags([net], "outside", "outside")
        self.assertIsNone(net.tag)
        # ... but the name is still assigned (metadata needs it)
        self.assertEqual(net.name, "NET 01")

    def test_adaptive_shrink_beats_giving_up(self):
        # a facet too flat for the full tag but big enough for 70 %
        net = make_net([(0, 0, 12, 3.4)])
        unfold.add_net_tags([net], "outside", "none")
        self.assertIsNotNone(net.tag)
        full = unfold._STYLES["number"]["size"]
        self.assertLess(net.tag[2], full)

    def test_marks_only_mode(self):
        net = make_net([(0, 0, 60, 60)])
        unfold.add_net_tags([net], "none", "outside")
        self.assertIsNotNone(net.tag)
        self.assertEqual(net.tag[3], "")  # no name text
        self.assertEqual(net.tag[4], "OUTSIDE")


class TagSvgTest(unittest.TestCase):
    def setUp(self):
        # minimal i18n: _ stays the identity (msgid == English word)
        self.net = make_net([(0, 0, 60, 60)])
        unfold.add_net_tags([self.net], "outside", "outside")

    def test_renders_name_and_side_word(self):
        items = unfold._tag_svg(self.net, 0.0, 0.0, 0.0, 100.0)
        joined = "\n".join(items)
        self.assertIn("NET 01", joined)
        self.assertIn("OUTSIDE", joined)
        # the triangle is a filled polygon
        self.assertIn("<polygon", joined)

    def test_inside_renders_mirrored_text(self):
        net = make_net([(0, 0, 60, 60)])
        unfold.add_net_tags([net], "inside", "inside")
        items = unfold._tag_svg(net, 0.0, 0.0, 0.0, 100.0)
        joined = "\n".join(items)
        self.assertIn("scale(-1 1)", joined)

    def test_rotation_is_carried_into_the_sheet(self):
        items = unfold._tag_svg(self.net, 10.0, 20.0, 30.0, 100.0)
        joined = "\n".join(items)
        # tag is horizontal in the net frame -> rotate(-30) on the sheet
        self.assertIn("rotate(-30.0", joined)


class TagMetaTest(unittest.TestCase):
    def test_tag_fields_are_meta_ready(self):
        net = make_net([(0, 0, 60, 60)])
        unfold.add_net_tags([net], "outside", "outside")
        x, y, size, name_text, side_msgid, name_inside, mark_inside = net.tag
        self.assertIsInstance(x, float)
        self.assertIsInstance(y, float)
        self.assertIsInstance(size, float)
        self.assertEqual(name_text, net.name)  # meta "name" == tag name
        self.assertIn(side_msgid, ("OUTSIDE", "INSIDE"))
        self.assertIsInstance(name_inside, bool)
        self.assertIsInstance(mark_inside, bool)


if __name__ == "__main__":
    unittest.main()
