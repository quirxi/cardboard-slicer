#!/usr/bin/env python3
"""Unit tests for attached tabs: base fold line, open tab outline and
the interrupted cut layer.

A glue tab must stay ATTACHED to its net: the laser cuts only the
three outer sides of the trapezoid, the attachment base stays uncut
and is scored as a fold line (same mountain/valley kind as the cut
pair's virtual fold - the tab folds up together with the partner
facet). The exports must reflect that: cut rings lose their tab base
segments and the tab outline is drawn open.

Interior fold edges are likewise uncuttable: two neighbouring facets
stay attached along their shared edge, so the cut rings must also
lose every fold edge (and with it the cut slivers of degenerate
hair-thin band facets, whose whole outline consists of fold edges).
"""
import sys
import unittest
from pathlib import Path

import numpy as np
from shapely.geometry import LineString, Polygon
from shapely.ops import unary_union

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO))

import unfold


class _FakeFacet:
    """Duck-typed Facet: local2d applies a 2D offset, plus the normal
    and origin _fold_kind needs for the tab base's fold kind."""

    def __init__(self, fid: int, dx: float = 0.0, dy: float = 0.0):
        self.fid = fid
        self.dx = dx
        self.dy = dy
        self.normal = np.array([0.0, 0.0, 1.0])
        self.origin = np.array([0.0, 0.0, 0.0])

    def local2d(self, pts) -> np.ndarray:
        p = np.asarray(pts, dtype=float)[:, :2]
        return p + np.array([self.dx, self.dy])


def u_slot(slot_far: float) -> Polygon:
    """Facet with a slot y in (8, slot_far), x in (30, 40), open at
    the right edge; the lower slot wall runs (30,8)-(40,8)."""
    return Polygon([(0, 0), (40, 0), (40, 8), (30, 8), (30, slot_far),
                    (40, slot_far), (40, 25), (0, 25)])


def wide_slot_world() -> tuple:
    """Two facets across a 12 mm slot: the cut pair maps the world
    edge (0,0)-(10,0) onto the lower slot wall (facet 0) and the upper
    slot wall (facet 1); the tab lands on facet 0 (lower id wins)."""
    lower = u_slot(20.0)
    upper = Polygon([(30, 20), (40, 20), (40, 32), (30, 32)])
    polys = {0: lower, 1: upper}
    offsets = [(30.0, 8.0), (30.0, 20.0)]
    cuts = [(0, 1, 0, 1)]
    return polys, offsets, cuts


def run_pass(polys: dict[int, Polygon], offsets: list[tuple[float, float]],
             cuts: list) -> tuple:
    """Run add_tabs_and_numbers on a synthetic single-net world; the
    facets carry normals/origins so the tab base gets a fold kind."""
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
    return net, facets


class TabBaseGeometryTest(unittest.TestCase):
    """Direct probes of the tab base / open outline helpers."""

    def test_base_is_first_ring_edge(self):
        tab = Polygon([(0, 0), (10, 0), (8, 5), (2, 5)])
        p1, p2 = unfold._tab_base(tab)
        self.assertEqual(p1, (0.0, 0.0))
        self.assertEqual(p2, (10.0, 0.0))

    def test_open_coords_drop_the_base(self):
        tab = Polygon([(0, 0), (10, 0), (8, 5), (2, 5)])
        pts = unfold._tab_open_coords(tab)
        # open path p2 -> tip -> p1: 4 points, starts at the base end
        self.assertEqual(len(pts), 4)
        self.assertEqual(tuple(pts[0]), (10.0, 0.0))
        self.assertEqual(tuple(pts[-1]), (0.0, 0.0))
        # the base segment (0,0)-(10,0) must NOT be part of the path
        path = LineString(pts)
        base = LineString([(0, 0), (10, 0)])
        self.assertAlmostEqual(path.intersection(base).length, 0.0,
                               places=9)

    def test_shrunk_base_is_reported(self):
        # a 0.5 base_scale candidate shrinks the base symmetrically
        poly = Polygon([(0, 0), (10, 0), (10, 20), (0, 20)])
        seg = ((0.0, 0.0), (10.0, 0.0))
        tab = unfold._tab_polygon(poly, seg, 0.5)
        self.assertIsNotNone(tab)
        p1, p2 = unfold._tab_base(tab)
        length = float(np.linalg.norm(np.asarray(p2) - np.asarray(p1)))
        self.assertAlmostEqual(length, 5.0, places=9)


class CutLineInterruptionTest(unittest.TestCase):
    """_cut_lines must remove the tab base from the facet ring."""

    def test_ring_splits_at_tab_base(self):
        polys, offsets, cuts = wide_slot_world()
        net, _facets = run_pass(polys, offsets, cuts)
        self.assertEqual(len(net.tabs), 1)
        lines = [LineString(c) for c in unfold._cut_lines(net)]
        tab = net.tabs[0][1]
        base = LineString(unfold._tab_base(tab))
        # no cut line covers the tab base any more
        for line in lines:
            self.assertLess(line.intersection(base).length,
                            1e-6 * base.length)
        # the rest of the outline is still fully present: the cut
        # pieces plus the bases reunite to the original rings
        cut_len = sum(line.length for line in lines)
        ring_len = sum(LineString(r).length
                       for poly in net.polys.values()
                       for r in [poly.exterior, *poly.interiors])
        # (places=4: the 1e-6 base buffers shave sub-nanometre slivers)
        self.assertAlmostEqual(cut_len + base.length, ring_len, places=4)

    def test_ring_without_tabs_stays_closed(self):
        net = unfold.Net()
        net.facets.append(0)
        net.polys[0] = Polygon([(0, 0), (10, 0), (10, 10), (0, 10)])
        net.placement[0] = (np.eye(2), np.zeros(2))
        lines = unfold._cut_lines(net)
        self.assertEqual(len(lines), 1)
        c = lines[0]
        self.assertEqual(c[0], c[-1])  # closed ring unchanged


class FoldEdgeNotCutTest(unittest.TestCase):
    """_cut_lines must remove interior fold edges from the facet rings.

    Two neighbouring facets stay attached along their shared edge: the
    laser must not sever the fold. Before the fix each ring kept the
    shared edge (once per neighbour, so twice in total), and every
    fold line was drawn - and would be cut - as a black line running
    right under the mountain/valley marks.
    """

    def test_shared_edge_is_removed_from_both_rings(self):
        net = unfold.Net()
        net.facets = [0, 1]
        net.polys[0] = Polygon([(0, 0), (10, 0), (10, 10), (0, 10)])
        net.polys[1] = Polygon([(10, 0), (20, 0), (20, 10), (10, 10)])
        net.placement[0] = (np.eye(2), np.zeros(2))
        net.placement[1] = (np.eye(2), np.zeros(2))
        net.folds = [((10.0, 0.0), (10.0, 10.0), "valley")]
        lines = [LineString(c) for c in unfold._cut_lines(net)]
        fold = LineString([(10.0, 0.0), (10.0, 10.0)])
        # no cut line covers the fold any more
        for line in lines:
            self.assertLess(line.intersection(fold).length, 1e-6)
        # both rings lost their shared edge: every remaining piece is
        # open and lives strictly on one side of the fold
        for line in lines:
            self.assertFalse(line.is_closed)
        # the cut pieces plus the fold edge (counted once per ring)
        # reunite to the original rings (places=4: the 1e-6 fold
        # buffers shave sub-nanometre slivers)
        cut_len = sum(line.length for line in lines)
        ring_len = sum(LineString(r).length
                       for poly in net.polys.values()
                       for r in [poly.exterior, *poly.interiors])
        self.assertAlmostEqual(cut_len + 2.0 * fold.length, ring_len,
                               places=4)

    def test_fold_edge_may_be_only_part_of_a_ring_edge(self):
        # a T-junction: the fold covers only the middle of the shared
        # ring edge, the ring must split into pieces around it
        net = unfold.Net()
        net.facets = [0, 1]
        net.polys[0] = Polygon([(0, 0), (10, 0), (10, 10), (0, 10)])
        net.polys[1] = Polygon([(4, 10), (6, 10), (6, 14), (4, 14)])
        net.placement[0] = (np.eye(2), np.zeros(2))
        net.placement[1] = (np.eye(2), np.zeros(2))
        net.folds = [((4.0, 10.0), (6.0, 10.0), "mountain")]
        lines = [LineString(c) for c in unfold._cut_lines(net)]
        fold = LineString([(4.0, 10.0), (6.0, 10.0)])
        for line in lines:
            self.assertLess(line.intersection(fold).length, 1e-6)
        # facet 1's ring is a closed rectangle minus its bottom edge:
        # one open U (length 10 minus the 1e-6 buffer shaves); facet
        # 0's top edge keeps its two outer shoulders
        u_shapes = [ln for ln in lines
                    if abs(ln.length - (2.0 + 2.0 * 4.0)) < 1e-4]
        self.assertEqual(len(u_shapes), 1)

    def test_hairline_slivers_cut_side_is_removed_too(self):
        # a hair-thin band whose left side is a fold (tree edge) and
        # whose right side is a cut pair: the fold side was already
        # removed, but the cut side used to survive as an uncuttable
        # slit - and rendered as a spurious black line next to the
        # score marks. It must go as well: the band folds flat instead.
        net = unfold.Net()
        net.facets = [0, 1, 2]
        net.polys[0] = Polygon([(0, 0), (10, 0), (10, 10), (0, 10)])
        net.polys[1] = Polygon([(10, 0), (20, 0), (20, 10), (10, 10)])
        # 0.05 mm band: mean ring width 2 * 0.5 / 20.1 ~ 0.05 mm,
        # below the 0.2 mm sliver threshold
        net.polys[2] = Polygon([(20, 0), (20.05, 0),
                                (20.05, 10), (20, 10)])
        for i in range(3):
            net.placement[i] = (np.eye(2), np.zeros(2))
        net.folds = [((10.0, 0.0), (10.0, 10.0), "valley")]
        lines = [LineString(c) for c in unfold._cut_lines(net)]
        band_left = LineString([(20.0, 0.0), (20.0, 10.0)])
        band_right = LineString([(20.05, 0.0), (20.05, 10.0)])
        for line in lines:
            self.assertLess(line.intersection(band_left).length, 1e-6)
            self.assertLess(line.intersection(band_right).length, 1e-6)
        # facet 0 keeps its U (30 mm), facet 1 keeps only its bottom
        # and top edges (10 mm each); the shared sliver edge is gone
        cut_len = sum(line.length for line in lines)
        self.assertAlmostEqual(cut_len, 50.0, places=3)

    def test_sliver_free_outline_stays_cut(self):
        # the inverse rule: a hair-thin band whose outline is NOWHERE
        # near a fold, a tab base or a regular neighbour ring carries
        # genuine net silhouette (e.g. a hole rim that degenerated into
        # a hair-thin annulus band). Dropping it used to erase whole
        # hole boundaries from the cut layer - it must stay cut.
        net = unfold.Net()
        net.facets = [0, 1]
        net.polys[0] = Polygon([(0, 0), (10, 0), (10, 10), (0, 10)])
        # 0.1 mm band placed 5 mm away from facet 0: its outline hugs
        # nothing, so the whole ring survives in the cut layer
        net.polys[1] = Polygon([(15, 0), (15.1, 0),
                                (15.1, 10), (15, 10)])
        for i in range(2):
            net.placement[i] = (np.eye(2), np.zeros(2))
        net.folds = []
        lines = [LineString(c) for c in unfold._cut_lines(net)]
        band = unary_union([LineString([(15.0, 0.0), (15.0, 10.0)]),
                            LineString([(15.1, 0.0), (15.1, 10.0)]),
                            LineString([(15.0, 0.0), (15.1, 0.0)]),
                            LineString([(15.0, 10.0), (15.1, 10.0)])])
        cut_u = unary_union([ln.buffer(1e-6) for ln in lines])
        self.assertLess(band.difference(cut_u).length, 1e-6)

    def test_sliver_hole_rim_of_annulus_stays_cut(self):
        # the real-world #119 case: a hair-thin ANNULUS band around a
        # hole. Its two rims are ~0.1 mm apart but share NOTHING with
        # the regular facets' rings, so both rims are silhouette and
        # must remain cut (only the parts hugging a fold may go).
        net = unfold.Net()
        net.facets = [0, 1]
        net.polys[0] = Polygon([(0, 0), (10, 0), (10, 10), (0, 10)])
        # 30 x 1 annulus with a 28 x 0.8 hole: mean ring width
        # 2 * (30 - 22.4) / 116 ~ 0.13 mm < the 0.2 mm threshold
        band = Polygon([(20, 0), (50, 0), (50, 1), (20, 1)],
                       holes=[[(22, 0.1), (48, 0.1),
                               (48, 0.9), (22, 0.9)]])
        self.assertLess(2.0 * band.area / band.length,
                        unfold._SLIVER_WIDTH_MM)
        net.polys[1] = band
        for i in range(2):
            net.placement[i] = (np.eye(2), np.zeros(2))
        net.folds = []
        cut_u = unary_union([LineString(c).buffer(1e-6)
                             for c in unfold._cut_lines(net)])
        # both rims of the hole stay cut
        for y in (0.1, 0.9):
            rim = LineString([(22, y), (48, y)])
            self.assertLess(rim.difference(cut_u).length, 1e-6)

    def test_hairline_band_made_of_folds_keeps_no_outline(self):
        # a degenerate 0.01 mm band facet whose two long sides are both
        # fold edges: after the fold differencing nothing cuttable may
        # remain of its outline - it folds flat onto its neighbour
        net = unfold.Net()
        net.facets = [0, 1, 2]
        net.polys[0] = Polygon([(0, 0), (10, 0), (10, 10), (0, 10)])
        net.polys[1] = Polygon([(10, 0), (20, 0), (20, 10), (10, 10)])
        net.polys[2] = Polygon([(20, 0), (20.01, 0),
                                (20.01, 10), (20, 10)])
        for i in range(3):
            net.placement[i] = (np.eye(2), np.zeros(2))
        net.folds = [((10.0, 0.0), (10.0, 10.0), "valley"),
                     ((20.0, 0.0), (20.0, 10.0), "valley"),
                     ((20.01, 0.0), (20.01, 10.0), "valley")]
        fold1 = LineString([(20.0, 0.0), (20.0, 10.0)])
        fold2 = LineString([(20.01, 0.0), (20.01, 10.0)])
        for coords in unfold._cut_lines(net):
            line = LineString(coords)
            self.assertLess(line.intersection(fold1).length, 1e-6)
            self.assertLess(line.intersection(fold2).length, 1e-6)


class EdgeNumberTabClearanceTest(unittest.TestCase):
    """Edge numbers must never sit on top of a glue tab outline.

    A tab gets CUT out along its outline, so a label crossing it would
    be severed - and even a merely touching label reads as garbled at
    print size. The caller passes the net's tab outlines (buffered) as
    hard blockers; the label must slide along its edge or shrink to
    keep clear.
    """

    def test_label_slides_off_a_tab_blocker(self):
        poly = Polygon([(0, 0), (40, 0), (40, 20), (0, 20)])
        seg = ((40.0, 0.0), (40.0, 20.0))
        # a tab juts into the facet right at the label's default spot
        blocker = Polygon([(36, 6), (40, 6), (40, 14), (36, 14)])
        result = unfold._place_label(poly, seg, 430, 2.5, placed=[],
                                     blockers=[blocker])
        self.assertIsNotNone(result)
        pos, angle, size, outside = result
        self.assertFalse(outside)
        box = Polygon(unfold._label_box(np.asarray(pos), angle, 430, size))
        self.assertFalse(box.intersects(blocker))
        self.assertTrue(poly.buffer(-0.25).contains(box))
        # sanity: without the blocker the label lands ON the tab
        plain = unfold._place_label(poly, seg, 430, 2.5, placed=[])
        self.assertIsNotNone(plain)
        ppos, pangle, psize, _poutside = plain
        pbox = Polygon(unfold._label_box(np.asarray(ppos), pangle,
                                         430, psize))
        self.assertTrue(pbox.intersects(blocker))


class NumberOnTabTest(unittest.TestCase):
    """Option B: the pair number is engraved ON the tab body.

    The tab side then gets NO separate edge number (the digits travel
    with the tab), the bare partner edge keeps its number. Tabs too
    small for their digits fall back to the classic edge numbers.
    """

    def test_number_fits_inside_a_big_tab(self):
        tab = Polygon([(0, 0), (30, 0), (26, 8), (4, 8)])
        result = unfold._place_number_on_tab(tab, ((0.0, 0.0), (30.0, 0.0)),
                                             42, 2.5)
        self.assertIsNotNone(result)
        pos, angle, size = result
        box = Polygon(unfold._label_box(np.asarray(pos), angle, 42, size))
        # kerf-safe: fully inside the tab with margin from the outline
        self.assertTrue(tab.buffer(-0.25).contains(box))

    def test_number_on_tiny_tab_falls_back(self):
        tab = Polygon([(0, 0), (4, 0), (3.4, 1.6), (0.6, 1.6)])
        result = unfold._place_number_on_tab(tab, ((0.0, 0.0), (4.0, 0.0)),
                                             1234, 2.5)
        self.assertIsNone(result)

    def test_number_near_the_base_when_the_centroid_misses(self):
        # strongly tapered tab: the centroid sits in the narrow tip
        # region, but the wide base region still holds the digits
        tab = Polygon([(0, 0), (12, 0), (2.6, 8), (1.4, 8)])
        result = unfold._place_number_on_tab(tab, ((0.0, 0.0), (12.0, 0.0)),
                                             419, 2.5)
        self.assertIsNotNone(result)
        pos, angle, size = result
        box = Polygon(unfold._label_box(np.asarray(pos), angle, 419, size))
        self.assertTrue(tab.buffer(-0.25).contains(box))
        # the digits sit in the base half, not out at the tip
        self.assertLess(pos[1], 4.0)

    def test_small_tab_rescued_by_the_on_tab_font_floor(self):
        # 3 digits at the 1.5 mm edge floor need ~4.2 mm of label
        # length: a 4.18 mm base tab can never hold them at that size,
        # but on-tab digits may go down to the 1.0 mm floor, which fits
        # horizontally even on this narrow tab
        tab = Polygon([(0, 0), (4.18, 0), (3.34, 5), (0.84, 5)])
        result = unfold._place_number_on_tab(tab, ((0.0, 0.0), (4.18, 0.0)),
                                             403, 2.5)
        self.assertIsNotNone(result)
        pos, angle, size = result
        self.assertEqual(size, unfold.TAB_NUMBER_MIN_SIZE)
        box = Polygon(unfold._label_box(np.asarray(pos), angle, 403,
                                        size, unfold.TAB_NUMBER_PAD))
        self.assertTrue(tab.buffer(-0.25).contains(box))

    def test_small_tab_rescued_by_the_vertical_fallback(self):
        # a 3.3 mm base tab cannot hold a 3-digit 1.0 mm label
        # horizontally either (the inner width stays below the 2.3 mm
        # box length), but the 90 deg fallback stacks the digits
        # across the 5 mm tab depth
        tab = Polygon([(0, 0), (3.3, 0), (3.1, 5), (0.2, 5)])
        result = unfold._place_number_on_tab(tab, ((0.0, 0.0), (3.3, 0.0)),
                                             403, 2.5)
        self.assertIsNotNone(result)
        pos, angle, size = result
        self.assertLessEqual(size, 1.25)  # on-tab floor region
        box = Polygon(unfold._label_box(np.asarray(pos), angle, 403,
                                        size, unfold.TAB_NUMBER_PAD))
        self.assertTrue(tab.buffer(-0.25).contains(box))
        self.assertAlmostEqual(abs(angle) % 180.0, 90.0, places=6)

    def test_skewed_small_tab_rescued_by_the_extra_tight_pass(self):
        # real-world #119 case (a small SKEWED tab on a degenerate
        # annulus band, shifted to the origin): base ~6.3 mm but the
        # body slants so much that even the 1.0 mm floor font has no
        # room at the 0.4 mm TAB_NUMBER_MARGIN. The final pass retries
        # with the extra-tight TAB_NUMBER_TIGHT_MARGIN region and a
        # finer candidate grid, so the number still lands ON the tab.
        tab = Polygon([(5.54, 4.78), (0.79, 0.69),
                       (3.89, 0.46), (5.31, 1.69)])
        seg = ((6.33, 5.47), (0.0, 0.0))
        result = unfold._place_number_on_tab(tab, seg, 401, 2.5)
        self.assertIsNotNone(result)
        pos, angle, size = result
        self.assertEqual(size, unfold.TAB_NUMBER_MIN_SIZE)
        box = Polygon(unfold._label_box(np.asarray(pos), angle, 401,
                                        size, unfold.TAB_NUMBER_PAD))
        self.assertTrue(tab.buffer(-unfold.TAB_NUMBER_TIGHT_MARGIN)
                        .contains(box))

    def test_tabbed_pair_numbers_only_the_partner_edge(self):
        polys, offsets, cuts = wide_slot_world()
        net, _facets = run_pass(polys, offsets, cuts)
        self.assertEqual(len(net.tabs), 1)
        number = net.tabs[0][3]
        if net.tabs[0][5] is not None:
            # number on the tab: exactly ONE edge number remains (the
            # bare partner side), and it is NOT the tab's facet
            sides = [(f, n) for f, _s, n, *_r in net.edge_numbers]
            self.assertEqual(sides, [(1, number)])
        else:
            # fallback: both sides numbered as before
            sides = [n for _f, _s, n, *_r in net.edge_numbers]
            self.assertEqual(sides, [number, number])


class TabBaseFoldKindTest(unittest.TestCase):
    """The tab base must carry the cut pair's virtual fold kind."""

    def test_tab_records_the_pair_fold_kind(self):
        polys, offsets, cuts = wide_slot_world()
        net, facets = run_pass(polys, offsets, cuts)
        self.assertEqual(len(net.tabs), 1)
        kind = net.tabs[0][4]
        expected = unfold._fold_kind(facets[0], facets[1])
        self.assertEqual(kind, expected)
        self.assertIn(kind, ("mountain", "valley"))

    def test_fold_kind_follows_pair_convexity(self):
        # convex pair (child centre behind the parent's plane) folds as
        # a mountain, a concave pair as a valley (_fold_kind contract)
        parent = _FakeFacet(0)
        child = _FakeFacet(1)
        child.origin = np.array([0.0, 0.0, -5.0])  # behind -> convex
        self.assertEqual(unfold._fold_kind(parent, child), "mountain")
        child.origin = np.array([0.0, 0.0, 5.0])   # in front -> concave
        self.assertEqual(unfold._fold_kind(parent, child), "valley")


if __name__ == "__main__":
    unittest.main()
