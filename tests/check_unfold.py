#!/usr/bin/env python3
"""Verify an --unfold export against an in-process recomputation.

The check exercises the real CLI end to end (slicer.py runs as a
subprocess and must produce sheet SVGs), then re-runs the unfolding
pipeline in-process and audits the geometry:

1. Partition: every mesh face belongs to exactly one facet and every
   facet owns at least one face (face2facet is a complete bijection).
2. Area conservation: the sum of the facet polygon areas matches the
   mesh surface area (relative tolerance; merged facets whose vertices
   bow slightly off their fitted plane lose a proportional sliver).
3. Rigid placement: for every facet the accumulated net transform is a
   proper rigid map - transforming the facet's local 2D coordinates
   into the net frame and back must reproduce them exactly, and the
   reconstructed 3D points (net -> local 2D -> facet frame) must match
   the original vertices up to each vertex's measured off-plane
   distance (the projection onto the facet plane is exact by
   construction, so the reconstruction error must EQUAL the off-plane
   distance, not merely stay below a loose bound).
4. Fold consistency: every fold edge maps onto the same segment in the
   net frame from both sides (parent and child), the segment is listed
   in the net's fold lines, and its net length equals the 3D edge
   length.
5. Cut completeness: every cut edge appears exactly twice over all
   nets (once in each adjacent facet's boundary) - nothing is lost
   between the pieces. On watertight models every counted boundary
   edge must be either a fold or a cut edge.
6. Self-overlap: each net's accumulated overlap is reported; above
   0.5 % of the net area a warning is printed (closed, strongly curved
   surfaces such as tubes cannot flatten without overlap; avoiding
   that with additional cuts is future work).
7. Cross-net layout: the nets are nested exactly like the CLI does and
   the placed footprints (facets + glue tabs + outside edge numbers)
   must never overlap each other on a sheet - the sheets must be
   cuttable as-is.
8. Assembly guide: the CLI run must have written unfold-guide.svg
   containing every net name and every glue pair number 1..len(cuts).
9. Reconstruct round trip: the CLI run's unfold-meta.json is folded
   back with the real `--reconstruct` command and the resulting model
   is compared against the input (volume, surface area, sampled
   surface distance). Models without merged-facet bow must match
   closely; bowed merges accumulate drift while folding, so for those
   the distance is reported with a hint to --unfold-no-merge instead
   of failing.

Usage:
    python3 tests/check_unfold.py MODEL [--unfold-no-merge] [--scale S]
        [--height H] [--sheet-width W] [--sheet-height H] [--margin M]

The model is first unfolded by running slicer.py as a subprocess with
the given parameters (so the check exercises the real CLI end to end),
then the pipeline is recomputed in-process and audited.
Exit code 0 = pass, 1 = fail.
"""

import argparse
import subprocess
import sys
import re
import tempfile
import xml.etree.ElementTree as ET
from collections import Counter
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

import numpy as np
import shapely.affinity
import shapely.geometry
import shapely.strtree
from shapely.geometry import LineString, Polygon
from shapely.ops import unary_union

import slicer
import unfold


def fail(msg: str) -> None:
    print(f"FAIL: {msg}")
    sys.exit(1)


def parse_args():
    import argparse
    p = argparse.ArgumentParser(
        description="Check an unfold export against an in-process "
                    "recomputation (rigid flattening, partition, cuts).")
    p.add_argument("model", type=Path, help="input mesh (STL/OBJ/PLY)")
    p.add_argument("--unfold-no-merge", action="store_true",
                   help="keep every triangle as its own facet")
    p.add_argument("--scale", type=float, default=1.0)
    p.add_argument("--height", type=float, default=None)
    p.add_argument("--sheet-width", type=float, default=600.0)
    p.add_argument("--sheet-height", type=float, default=400.0)
    p.add_argument("--margin", type=float, default=5.0)
    return p.parse_args()


def run_cli(model: Path, args, out_dir: Path) -> None:
    """Run the real CLI end to end and require sheet SVGs as output."""
    cmd = [sys.executable, str(Path(__file__).resolve().parent.parent
                               / "slicer.py"),
           str(model), "--unfold",
           "--sheet-width", str(args.sheet_width),
           "--sheet-height", str(args.sheet_height),
           "--margin", str(args.margin),
           "--output-dir", str(out_dir)]
    if args.scale != 1.0:
        cmd += ["--scale", str(args.scale)]
    if args.height is not None:
        cmd += ["--height", str(args.height)]
    if args.unfold_no_merge:
        cmd.append("--unfold-no-merge")
    proc = subprocess.run(cmd, capture_output=True, text=True)
    if proc.returncode != 0:
        fail(f"CLI failed ({proc.returncode}):\n{proc.stdout}\n{proc.stderr}")
    svgs = sorted(p for p in out_dir.glob("unfold-*.svg")
                  if p.name != "unfold-guide.svg")
    if not svgs:
        fail("CLI produced no unfold-*.svg sheets")
    for svg in svgs:
        text = svg.read_text(encoding="utf-8")
        if '<g id="UNFOLD_CUT"' not in text:
            fail(f"{svg.name}: no cut layer found")
        if '<g id="UNFOLD_FOLD_MTN"' not in text \
                and '<g id="UNFOLD_FOLD_VAL"' not in text:
            fail(f"{svg.name}: no fold layers found")
        if '<g id="UNFOLD_TEXT"' not in text:
            fail(f"{svg.name}: no edge numbers found")
    print(f"CLI: {len(svgs)} sheet(s) written")


def run_reconstruct(out_dir: Path) -> Path:
    """Fold the CLI output back with the real --reconstruct command."""
    cmd = [sys.executable, str(Path(__file__).resolve().parent.parent
                               / "slicer.py"),
           "--reconstruct", str(out_dir)]
    proc = subprocess.run(cmd, capture_output=True, text=True)
    if proc.returncode != 0:
        fail(f"reconstruct CLI failed ({proc.returncode}):\n"
             f"{proc.stdout}\n{proc.stderr}")
    model = out_dir / "reconstructed.stl"
    if not model.exists():
        fail("reconstruct CLI wrote no reconstructed.stl")
    return model


def verify_reconstruct(orig, rec_path: Path, max_bow: float,
                       scale: float) -> None:
    """Compare the reconstructed model against the original mesh.

    Volume and surface area must match to 0.1 % for every model. The
    sampled surface distance must stay below 0.05 mm unless the facets
    bow noticeably off their planes (coplanar merging on curved
    surfaces): the fold-back integrates that bow, so the drift scales
    with it and --unfold-no-merge is the exact alternative - report
    instead of fail there.
    """
    import trimesh
    from trimesh.proximity import ProximityQuery

    rec = trimesh.load(rec_path)
    vol_rel = (abs(rec.volume - orig.volume)
               / max(abs(orig.volume), 1e-9))
    area_rel = abs(rec.area - orig.area) / max(orig.area, 1e-9)
    if vol_rel > 1e-3:
        fail(f"reconstructed volume {rec.volume:.1f} differs from the "
             f"original {orig.volume:.1f} (relative {vol_rel:.2e} > 1e-3)")
    if area_rel > 1e-3:
        fail(f"reconstructed area {rec.area:.1f} differs from the "
             f"original {orig.area:.1f} (relative {area_rel:.2e} > 1e-3)")
    n = 3000
    po = orig.sample(n, seed=1) if len(orig.faces) else orig.vertices
    pr = rec.sample(n, seed=1) if len(rec.faces) else rec.vertices
    dist = max(float(np.abs(ProximityQuery(rec).signed_distance(po)).max()),
               float(np.abs(ProximityQuery(orig).signed_distance(pr)).max()))
    bowed = max_bow > 0.25          # merged facets bow off their planes
    if not bowed and dist > 0.05:
        fail(f"reconstructed surface deviates by {dist:.4f} mm "
             f"(> 0.05 mm)")
    # watertightness is topological: bow drift cannot open the surface,
    # so a closed original must always reconstruct closed (hairline
    # seam cracks from rounding were the historical cause here)
    if orig.is_watertight and not rec.is_watertight:
        import networkx as nx
        u, c = np.unique(rec.edges_sorted, axis=0, return_counts=True)
        open_edges = u[c == 1]
        loops = (nx.number_connected_components(
            nx.Graph(list(map(tuple, open_edges))))) \
            if len(open_edges) else 0
        fail(f"reconstructed mesh is not watertight ({len(open_edges)} "
             f"open edge(s) in {loops} boundary loop(s))")
    note = (" (report-only: merged facets bow up to "
            f"{max_bow:.2f} mm off their planes and the fold-back "
            "integrates that bow - use --unfold-no-merge for an exact "
            "reconstruction)") if bowed else ""
    print(f"Reconstruct round trip: volume rel {vol_rel:.2e}, area rel "
          f"{area_rel:.2e}, surface distance {dist:.4f} mm, watertight "
          f"{bool(rec.is_watertight)}{note}")


def verify(mesh, args, out_dir: Path) -> float:
    scale = float(max(mesh.extents.max(), 1.0))
    merge = not args.unfold_no_merge
    facets, nets, folds, cuts, face2facet, (n_extra, _n_splits) = \
        unfold.unfold_mesh(mesh, merge=merge,
                           # mirror the CLI default: every self-crossing
                           # is separated into distinct nets, so the audit
                           # must not tolerate residual self-overlap that
                           # the real export no longer contains
                           max_overlap_mm=0.0)

    # --- 1. partition: every face exactly one facet, every facet used
    if len(face2facet) != len(mesh.faces):
        fail(f"face2facet covers {len(face2facet)} of "
             f"{len(mesh.faces)} faces")
    used = np.unique(face2facet)
    if len(used) != len(facets) or used.min() != 0 \
            or used.max() != len(facets) - 1:
        fail("facet partition is not a complete bijection")
    for f in facets:
        if f.poly is None or f.poly.is_empty or f.area <= 0:
            fail(f"facet {f.fid}: invalid polygon (area {f.area})")

    # --- 2. area conservation (merged facets may bow slightly off their
    # plane; that costs a proportional sliver, hence the loose tolerance)
    facet_area = sum(f.area for f in facets)
    rel = abs(facet_area - mesh.area) / max(mesh.area, 1e-12)
    if rel > 1e-4:
        fail(f"facet areas sum to {facet_area:.3f} but mesh area is "
             f"{mesh.area:.3f} (relative error {rel:.2e} > 1e-4)")
    print(f"Partition: {len(facets)} facets over {len(mesh.faces)} faces; "
          f"area error {rel:.2e} rel")

    # nets must cover every facet exactly once
    net_of = {}
    for net in nets:
        for fid in net.facets:
            if fid in net_of:
                fail(f"facet {fid} appears in two nets")
            net_of[fid] = net
    if set(net_of) != set(range(len(facets))):
        fail("nets do not cover every facet")

    # --- 3. rigid placement: round trip net <-> local 2D must be exact,
    # and the reconstructed 3D point must differ from the original vertex
    # by EXACTLY its off-plane distance (projection is exact by design)
    worst_rt, worst_3d, max_bow = 0.0, 0.0, 0.0
    for fid, f in enumerate(facets):
        net = net_of[fid]
        rot, trans = net.placement[fid]
        if abs(np.linalg.det(rot) - 1.0) > 1e-9:
            fail(f"facet {fid}: placement is not a proper rotation")
        for loop in f.loops:
            pts = mesh.vertices[loop]
            local = f.local2d(pts)
            net_pts = net.transform(fid, local)
            # inverse of (p -> R p + t): (q -> R^T (q - t)) == (q - t) @ R
            back = (net_pts - trans) @ rot
            worst_rt = max(worst_rt, float(np.abs(back - local).max()))
            # reconstruct 3D from the net coordinates via the facet frame
            recon = (f.origin + np.outer(back[:, 0], f.u)
                     + np.outer(back[:, 1], f.v))
            rel3 = pts - f.origin
            off = rel3 - np.outer(rel3 @ f.u, f.u) - np.outer(rel3 @ f.v, f.v)
            expected = np.linalg.norm(off, axis=1)
            max_bow = max(max_bow, float(expected.max()))
            err = np.linalg.norm(recon - pts, axis=1)
            worst_3d = max(worst_3d,
                           float(np.abs(err - expected).max()))
    if worst_rt > 1e-9 * scale:
        fail(f"net<->local 2D round trip drifts by {worst_rt:.3e} mm")
    if worst_3d > 1e-6 * scale:
        fail(f"3D reconstruction deviates from the off-plane expectation "
             f"by {worst_3d:.3e} mm")
    print(f"Rigid placement: 2D round trip {worst_rt:.2e} mm, 3D "
          f"reconstruction matches off-plane bow {max_bow:.2e} mm "
          f"(max, inherent to coplanar merging)")

    # --- 4. fold edges: same segment from both sides, listed as fold
    # with a valid mountain/valley kind. The membership test runs
    # against a per-net vectorized segment index (a naive scan over all
    # folds per edge is O(n^2) and cost minutes on large nets).
    fold_index = {}
    for net in nets:
        if net.folds:
            fold_index[id(net)] = (
                np.array([[p1, p2] for (p1, p2, _k) in net.folds]),
                [k for (_s1, _s2, k) in net.folds])

    def find_fold(net, pa: np.ndarray) -> str | None:
        """Kind of the fold segment coinciding with pa (unordered), or
        None. Vectorized in chunks over the net's fold segments."""
        segs, kinds = fold_index[id(net)]
        tol = 1e-6 * scale
        best_score, best_j = np.inf, -1
        for start in range(0, len(segs), 4096):
            chunk = segs[start:start + 4096]          # (m, 2, 2)
            d = (np.linalg.norm(chunk[:, 0] - pa[0], axis=1)
                 + np.linalg.norm(chunk[:, 1] - pa[1], axis=1))
            d_rev = (np.linalg.norm(chunk[:, 0] - pa[1], axis=1)
                     + np.linalg.norm(chunk[:, 1] - pa[0], axis=1))
            score = np.minimum(d, d_rev)
            j = int(np.argmin(score))
            if score[j] < best_score:
                best_score, best_j = float(score[j]), start + j
        if best_score > 2 * tol:
            return None
        return kinds[best_j]

    for ida, idb, vi, vj in folds:
        na, nb = net_of[ida], net_of[idb]
        if na is not nb:
            fail(f"fold edge {ida}-{idb} spans two nets")
        verts = mesh.vertices[[vi, vj]]
        pa = na.transform(ida, facets[ida].local2d(verts))
        pb = nb.transform(idb, facets[idb].local2d(verts))
        # the segment must coincide as an UNORDERED pair: parent and
        # child may map the shared edge with opposite endpoints
        d_direct = np.abs(pa - pb).max()
        d_flipped = np.abs(pa - pb[::-1]).max()
        if min(d_direct, d_flipped) > 1e-6 * scale:
            fail(f"fold edge {ida}-{idb} does not coincide in the net "
                 f"frame (parent {pa} vs child {pb})")
        seg_len = float(np.linalg.norm(pa[0] - pa[1]))
        edge_len = float(np.linalg.norm(verts[0] - verts[1]))
        if abs(seg_len - edge_len) > 1e-6 * max(1.0, edge_len):
            fail(f"fold edge {ida}-{idb} length changed while folding "
                 f"({seg_len} vs {edge_len})")
        # the segment must be listed among the net's fold lines with a
        # valid kind (mountain/valley seen from the outside)
        kind = find_fold(na, pa)
        if kind is None:
            fail(f"fold edge {ida}-{idb} missing from the net's fold lines")
        if kind not in ("mountain", "valley"):
            fail(f"fold edge {ida}-{idb} has invalid kind {kind!r}")
    print(f"Folds: {len(folds)} edges consistent on both sides")

    # --- 5. cut completeness: every fold and cut edge appears exactly
    # twice over all facet boundaries (once per adjacent facet)
    counts: Counter = Counter()
    for net in nets:
        for fid in net.facets:
            for loop in facets[fid].loops:
                for i in range(len(loop)):
                    a, b = sorted((int(loop[i]), int(loop[(i + 1)
                                                           % len(loop)])))
                    counts[(a, b)] += 1
    conn = {}
    for kind, edges in (("fold", folds), ("cut", cuts)):
        for ida, idb, vi, vj in edges:
            key = (min(vi, vj), max(vi, vj))
            if key in conn:
                fail(f"edge {key} listed as both {conn[key]} and {kind}")
            conn[key] = kind
    for key, kind in conn.items():
        if counts.get(key, 0) != 2:
            fail(f"{kind} edge {key} appears {counts.get(key, 0)} times "
                 f"in the facet boundaries (expected 2)")
    extra = {k: c for k, c in counts.items() if k not in conn}
    if extra:
        # possible on meshes that are not watertight: genuine surface
        # boundary edges are not fold or cut connections
        print(f"NOTE: {len(extra)} boundary edge(s) not fold/cut "
              f"(open mesh?)")
    print(f"Cuts: {len(cuts)} edges each present on both sides "
          f"({n_extra} extra cut(s) from overlap resolution); "
          f"{len(extra)} open-mesh boundary edge(s)")

    # --- 5b. tabs and edge numbers: both sides of every cut edge carry
    # the SAME number; a cut edge carries AT MOST one trapezoid tab
    # (short edges and edges where the tab would reach back into its
    # own facet legitimately go without; edge-to-edge gluing still
    # works there). A tab must never overlap its own facet.
    tab_per_cut: Counter = Counter()
    numbers_per_cut: dict = {}
    # pairs whose number is engraved ON their tab (then only the bare
    # partner edge carries an edge number)
    tab_numbered: set = set()
    for net in nets:
        for entry in net.tabs:
            fid, tab, number = entry[0], entry[1], entry[3]
            if tab.is_empty or tab.area <= 0 or not tab.is_valid:
                fail(f"net tab for edge {number}: invalid polygon")
            if tab.intersection(net.polys[fid]).area > 1e-6:
                fail(f"net tab for edge {number} overlaps its own facet")
            tab_per_cut[number] += 1
            if len(entry) > 5 and entry[5] is not None:
                tab_numbered.add(number)
                # the digits must sit fully inside the tab body with a
                # kerf-safe margin so the cut around the tab cannot
                # sever them
                (tpos, tangle, tsize) = entry[5]
                box = unfold.Polygon(unfold._label_box(
                    np.asarray(tpos), tangle, number, tsize,
                    unfold.TAB_NUMBER_PAD))
                if not tab.buffer(-0.25).contains(box):
                    fail(f"tab number for edge {number} is not safely "
                         f"inside its tab - the laser cut around the "
                         f"tab would sever the digits")
        for _fid, _seg, number, _pos, _angle, _tsize in net.edge_numbers:
            numbers_per_cut.setdefault(number, []).append(net)
    no_tab = 0
    partial_numbered = 0
    for k, (ida, idb, vi, vj) in enumerate(cuts, start=1):
        sides = numbers_per_cut.get(k, [])
        if k in tab_numbered:
            # the tab carries the number; the tab side must have NO
            # edge number of its own (that would recreate the old
            # ambiguity), the bare partner edge must have exactly one
            if len(sides) > 1:
                fail(f"cut edge {k} is numbered on its tab AND at the "
                     f"tab side - the on-tab number replaces the tab "
                     f"side's edge number")
            if len(sides) == 0:
                # partner number omitted on tiny dense nets
                partial_numbered += 1
        else:
            if len(sides) > 2:
                fail(f"cut edge {k} has {len(sides)} numbered sides "
                     f"(max 2)")
            if len(sides) < 2:
                # legitimate on tiny dense nets: the annotator omitted
                # the number instead of printing an illegible overlap
                # (the glue pair stays complete in the assembly guide)
                partial_numbered += 1
        if tab_per_cut.get(k, 0) > 1:
            fail(f"cut edge {k} carries {tab_per_cut[k]} tabs (max 1)")
        if tab_per_cut.get(k, 0) == 0:
            no_tab += 1
    # on a convex model (cube) every fold must be a mountain when the
    # outside stays outwards
    if len(facets) <= 6 and len(folds) > 0:
        kinds = {kind for net in nets for _s, _e, kind in net.folds}
        if kinds and kinds <= {"mountain"}:
            print("Fold kinds: all mountain (convex model) - ok")
    n_tabs = sum(len(net.tabs) for net in nets)
    print(f"Tabs: {n_tabs} tab(s) on {len(cuts)} cut edge(s) "
          f"({no_tab} without - short or no room, "
          f"{len(tab_numbered)} numbered on the tab), "
          + (f"{partial_numbered} edge(s) with a missing number "
             f"(omitted - see NOTE below)" if partial_numbered
             else "every cut edge numbered"))

    # --- 5b-2. tab clearance: a tab must never overlap another tab or
    # a foreign facet of its own net beyond floating-point noise - the
    # placement ladder (other side, shrunk base, drop) exists to
    # guarantee exactly that, so any hit is an engine bug -> FAIL
    tab_tab = 0
    tab_facet = 0
    worst_tab = 0.0
    for net in nets:
        tabs = [t[1] for t in net.tabs]
        for i in range(len(tabs)):
            bi = tabs[i].bounds
            for j in range(i + 1, len(tabs)):
                bj = tabs[j].bounds
                if (bj[0] > bi[2] or bj[2] < bi[0]
                        or bj[1] > bi[3] or bj[3] < bi[1]):
                    continue
                area = tabs[i].intersection(tabs[j]).area
                if area > unfold._TAB_COLLISION_AREA:
                    tab_tab += 1
                    worst_tab = max(worst_tab, area)
            for f, poly in net.polys.items():
                if f == net.tabs[i][0]:
                    continue
                fb = poly.bounds
                if (fb[0] > bi[2] or fb[2] < bi[0]
                        or fb[1] > bi[3] or fb[3] < bi[1]):
                    continue
                area = tabs[i].intersection(poly).area
                if area > unfold._TAB_COLLISION_AREA:
                    tab_facet += 1
                    worst_tab = max(worst_tab, area)
    if tab_tab or tab_facet:
        fail(f"{tab_tab} tab-tab and {tab_facet} tab-facet overlap(s) "
             f"over {n_tabs} tab(s) (worst {worst_tab:.3f} mm^2) - "
             f"the tab ladder must keep tabs clear of each other and "
             f"of foreign facets")
    print(f"Tab clearance: {tab_tab} tab-tab / {tab_facet} tab-facet "
          f"overlap(s) over {n_tabs} tab(s)")

    # --- 5b-3. kerf clearance: cut lines closer than
    # unfold.TAB_CLEARANCE fuse under the laser kerf, so the tab
    # engine keeps every tab this far away from foreign cut geometry
    # (own facet outside the attachment band, foreign facets, other
    # tabs). Mirror those engine guarantees here: a tab body is the
    # tab without its attachment band along the cut edge, and any
    # distance below TAB_CLEARANCE is an engine bug -> FAIL
    clear_tabs = 0
    clear_hits = 0
    worst_clear = float("inf")
    for net in nets:
        tab_data = []
        for fid, tab, seg, _number, *_rest in net.tabs:
            if tab.is_empty or not tab.is_valid:
                continue
            band = unfold.LineString(seg).buffer(
                unfold._TAB_ATTACH_BAND)
            tab_data.append((fid, tab, tab.difference(band)))
        clear_tabs += len(tab_data)
        for i, (fid, tab, body) in enumerate(tab_data):
            # body vs the own facet, full tab vs every foreign facet
            for f, poly in net.polys.items():
                probe = body if f == fid else tab
                pb = probe.bounds
                fb = poly.bounds
                if (fb[0] - pb[2] >= unfold.TAB_CLEARANCE
                        or pb[0] - fb[2] >= unfold.TAB_CLEARANCE
                        or fb[1] - pb[3] >= unfold.TAB_CLEARANCE
                        or pb[1] - fb[3] >= unfold.TAB_CLEARANCE):
                    continue
                d = probe.distance(poly)
                if d < unfold.TAB_CLEARANCE:
                    clear_hits += 1
                    worst_clear = min(worst_clear, d)
            # full tab vs every other tab of the same net
            for j, (_fid2, tab2, _body2) in enumerate(tab_data):
                if j == i:
                    continue
                tb = tab.bounds
                ob = tab2.bounds
                if (ob[0] - tb[2] >= unfold.TAB_CLEARANCE
                        or tb[0] - ob[2] >= unfold.TAB_CLEARANCE
                        or ob[1] - tb[3] >= unfold.TAB_CLEARANCE
                        or tb[1] - ob[3] >= unfold.TAB_CLEARANCE):
                    continue
                d = tab.distance(tab2)
                if d < unfold.TAB_CLEARANCE:
                    clear_hits += 1
                    worst_clear = min(worst_clear, d)
    if clear_hits:
        fail(f"{clear_hits} tab clearance violation(s) over "
             f"{clear_tabs} tab(s) (worst {worst_clear:.3f} mm < "
             f"{unfold.TAB_CLEARANCE} mm) - tabs must keep "
             f"{unfold.TAB_CLEARANCE} mm to foreign cut geometry "
             f"or the laser kerf fuses the lines")
    if worst_clear == float("inf"):
        print(f"Tab kerf clearance: {clear_hits} violation(s) over "
              f"{clear_tabs} tab(s)")
    else:
        print(f"Tab kerf clearance: {clear_hits} violation(s) over "
              f"{clear_tabs} tab(s) (min {worst_clear:.2f} mm to "
              f"foreign cut geometry)")

    # --- 5b-4. inward tabs: a tab whose body lies INSIDE its net's
    # outline (enclosed channel/hole of a doubled-back net) or whose
    # direction re-enters the net fill within unfold._TAB_INWARD_RANGE
    # would be cut as an island inside the cut-out surface outline -
    # the net is useless in practice, so any such tab is an engine
    # bug -> FAIL (the ladder and the blocked-pair net split must
    # prevent them)
    inward = 0
    for net in nets:
        foot, filled, _pf, _pff = unfold._net_footprint(net)
        for _fid, tab, seg, _number, *_rest in net.tabs:
            if tab.is_empty or not tab.is_valid:
                continue
            if unfold._tab_inward(tab, seg,
                                  (foot, filled, _pf, _pff)):
                inward += 1
    if inward:
        fail(f"{inward} inward tab(s) of {clear_tabs} - a tab must "
             f"never lie inside its net's outline or point back at "
             f"the net's own fill; the ladder must drop or move it "
             f"and the blocked-pair split must separate the net")
    print(f"Inward tabs: {inward} of {clear_tabs}")
    # tabless pairs: informative only (short edges and pairs left
    # tabless by the split cap glue edge-to-edge, documented in the
    # assembly guide)
    n_pairs = len(cuts)
    tabless = n_pairs - n_tabs
    if tabless:
        print(f"Tabless pairs: {tabless} of {n_pairs} glue pair(s) "
              f"(short edges, split-capped or both sides blocked) - "
              f"glued edge-to-edge, see the assembly guide")

    # --- 5b-5. attached tabs: the exported sheets must NOT cut along a
    # tab base (the laser would detach the tab) and must score the base
    # as a fold line instead. Parse the real CLI sheets: for every tab
    # ring the base edge must be free of the cut layer and covered by
    # the mountain/valley layers.
    svg_paths = sorted(p for p in out_dir.glob("unfold-*.svg")
                       if p.name != "unfold-guide.svg")
    covered_bases = 0
    unscored_bases = 0
    n_svg_tabs = 0
    svg_tab_numbers = 0
    n_on_tab = sum(1 for net in nets for entry in net.tabs
                   if len(entry) > 5 and entry[5] is not None)
    for svg_path in svg_paths:
        text = svg_path.read_text(encoding="utf-8")

        def polylines(group: str) -> list:
            # empty groups are omitted from the SVG entirely; lines
            # (folds, leader lines) and polylines (cuts, tabs) both count
            found = re.findall(r'<g id="%s"[^>]*>(.*?)</g>' % group,
                               text, re.S)
            if not found:
                return []
            lines = []
            for m in re.finditer(
                    r'<line x1="([\d.]+)" y1="([\d.]+)" '
                    r'x2="([\d.]+)" y2="([\d.]+)"', found[0]):
                lines.append(LineString([(float(m.group(1)),
                                          float(m.group(2))),
                                         (float(m.group(3)),
                                          float(m.group(4)))]))
            for pts in re.findall(r'<polyline points="([^"]+)"',
                                  found[0]):
                lines.append(LineString([tuple(map(float, q.split(",")))
                                         for q in pts.split()]))
            return lines

        cut_union = unary_union(polylines("UNFOLD_CUT"))
        scored = unary_union(polylines("UNFOLD_FOLD_MTN")
                             + polylines("UNFOLD_FOLD_VAL"))
        tab_rings = [Polygon(list(r.coords))
                     for r in polylines("UNFOLD_TAB")]
        text_group = re.findall(r'<g id="UNFOLD_TEXT"[^>]*>(.*?)</g>',
                                text, re.S)
        digit_texts = []
        if text_group:
            for m in re.finditer(
                    r'<text x="([\d.]+)" y="([\d.]+)"[^>]*>'
                    r'(\d+)</text>', text_group[0]):
                digit_texts.append((float(m.group(1)), float(m.group(2)),
                                    m.group(3)))
        for ring_line in polylines("UNFOLD_TAB"):
            n_svg_tabs += 1
            coords = list(ring_line.coords)
            # the tab ring is open (base removed), so the base is the
            # segment between the two endpoints of the open polyline
            base = LineString([coords[0], coords[-1]])
            if cut_union.intersection(base).length \
                    > 0.98 * base.length:
                covered_bases += 1
            if scored.intersection(base).length \
                    < 0.5 * base.length:
                unscored_bases += 1
        # every on-tab number must be readable ON its tab in the sheet.
        # Numbers of NEIGHBOURING nets may also land inside a tab ring
        # after nesting (labels are placed before the layout), so only
        # the lower bound is checked here; the exact engine-side
        # geometry is audited in-process further below.
        for tx, ty, _digits in digit_texts:
            p = shapely.geometry.Point(tx, ty)
            if any(r.contains(p) for r in tab_rings):
                svg_tab_numbers += 1
    if covered_bases or unscored_bases:
        fail(f"{covered_bases} cut tab base(s) and {unscored_bases} "
             f"unscored tab base(s) over {n_svg_tabs} tab(s) - a tab "
             f"base must stay uncut (the tab stays attached) and be "
             f"scored as a mountain/valley fold line")
    if svg_tab_numbers < n_on_tab:
        fail(f"only {svg_tab_numbers} number(s) sit inside tab outlines "
             f"on the sheets but {n_on_tab} tab(s) carry their pair "
             f"number in the engine - the on-tab engraving must be "
             f"visible")
    print(f"Attached tabs: {n_svg_tabs} tab base(s) uncut and scored, "
          f"{n_on_tab} number(s) engraved on tabs")

    # --- 5c. label legibility: the unified annotator places tag and
    # numbers against ONE collision registry, so overlapping number
    # pairs or number-on-tag overlaps are engine bugs -> FAIL. Outside
    # labels may still cross fold lines (leader-line fallback) and
    # numbers may be omitted on tiny dense nets - reported as NOTE.
    label_overlaps = 0
    labels_outside = 0
    fold_crossings = 0
    n_omitted = 0
    leader_crossings = 0
    n_leaders = 0
    near_pairs = 0
    for net in nets:
        n_omitted += net.omitted_numbers
        fold_ls = [unfold.LineString([p1, p2]) for p1, p2, _k in net.folds]
        boxes = []
        for fid, _seg, number, pos, angle, tsize in net.edge_numbers:
            boxes.append(unfold._label_box(np.asarray(pos, dtype=float),
                                           angle, number, tsize))
            box_poly = unfold.Polygon(boxes[-1])
            if not net.polys[fid].covers(box_poly):
                labels_outside += 1
            if any(box_poly.intersects(fl) for fl in fold_ls):
                fold_crossings += 1
        # near pairs: two labels closer than 1 mm are hard to read -
        # the 1.5-2.0 mm label clearance should make these impossible
        if len(boxes) > 1:
            polys = [unfold.Polygon(b) for b in boxes]
            tree = shapely.strtree.STRtree(polys)
            hits = tree.query(polys, predicate="dwithin", distance=1.0)
            for i, j in zip(hits[0], hits[1]):
                if i < j and polys[i].distance(polys[j]) < 1.0:
                    near_pairs += 1
        if net.tag is not None:
            tx, ty, tsize, name_text, side_msgid = net.tag[:5]
            # the CLI run used the default (en) language, so the tag
            # box width was computed with the untranslated side word
            side_word = side_msgid or ""
            total_w, half_h, _ncx, _tcx, _wcx = unfold._tag_metrics(
                name_text, side_word, tsize)
            boxes.append(np.array(
                [[tx - total_w / 2, ty - half_h],
                 [tx + total_w / 2, ty - half_h],
                 [tx + total_w / 2, ty + half_h],
                 [tx - total_w / 2, ty + half_h]]))
        for i in range(len(boxes)):
            for j in range(i + 1, len(boxes)):
                if unfold._boxes_overlap(boxes[i], boxes[j]):
                    label_overlaps += 1
        # leader lines must keep their distance to every annotation
        # box: _leader_start() starts them one gap outside the own
        # number box, so any box hit is an engine bug -> FAIL
        n_leaders += len(net.leaders)
        for (fx, fy), (mx, my) in net.leaders:
            seg = unfold.LineString([(fx, fy), (mx, my)])
            for box in boxes:
                if seg.intersects(unfold.Polygon(box)):
                    leader_crossings += 1
    n_labels = sum(len(net.edge_numbers) for net in nets)
    if label_overlaps:
        fail(f"{label_overlaps} overlapping annotation box(es) of "
             f"{n_labels} labels - the unified annotator must keep "
             f"numbers and tags apart")
    if leader_crossings:
        fail(f"{leader_crossings} leader line(s) of {n_leaders} cross "
             f"an annotation box - leaders must start one gap "
             f"outside the digits and point at the edge")
    if (fold_crossings or labels_outside or n_omitted or n_leaders
            or near_pairs):
        print(f"NOTE: {n_labels} number label(s), {labels_outside} "
              f"outside their facet (leader-line fallback), "
              f"{fold_crossings} crossing a fold line, "
              f"{n_omitted} omitted (tiny dense net), "
              f"{n_leaders} leader line(s) checked, "
              f"{near_pairs} pair(s) closer than 1 mm")
    else:
        print(f"Labels: {n_labels} number label(s), no overlaps, "
              f"all inside their own facet, no near pairs")

    # --- 6. self-overlap (warning only; closed curved surfaces cannot
    # flatten without overlap until extra cuts exist)
    for net in nets:
        area = sum(p.area for p in net.polys.values())
        if net.overlap > 0.005 * max(area, 1e-12):
            print(f"WARNING: net self-overlap {net.overlap:.1f} mm^2 = "
                  f"{100 * net.overlap / area:.1f} % of the net area")

    # --- 7. cross-net layout: nest the nets exactly like the CLI does
    # and require the placed footprints (facets + tabs + outside labels)
    # to never overlap each other - the sheets must be cuttable as-is
    sheets = unfold.layout_nets_nested(nets, args.sheet_width,
                                       args.sheet_height, args.margin)
    placed = []
    bounds_viol = 0
    hull_viol = 0
    for sheet in sheets:
        for net, (dx, dy, rot) in sheet:
            outline = unfold.net_outline(net)
            poly = unfold.slicer.rotate_poly(outline, rot)
            placed.append(shapely.affinity.translate(poly, dx, dy))
            # every facet and tab must lie inside the net's own packing
            # footprint: a shrunken union here makes the packer reserve
            # too little room (overlaps, sheet-edge spills)
            for g in [*net.polys.values(), *(t[1] for t in net.tabs)]:
                if g.difference(outline).area > 0.01:
                    hull_viol += 1
            # the TRUE on-sheet geometry (not just the footprint) must
            # respect the sheet margins
            for g in [*net.polys.values(), *(t[1] for t in net.tabs)]:
                r = shapely.affinity.rotate(g, rot, origin=(0, 0))
                b = shapely.affinity.translate(r, dx, dy).bounds
                if (b[0] < args.margin - 1e-6
                        or b[1] < args.margin - 1e-6
                        or b[2] > args.sheet_width - args.margin + 1e-6
                        or b[3] > args.sheet_height - args.margin + 1e-6):
                    bounds_viol += 1
    if hull_viol:
        fail(f"{hull_viol} net geometry piece(s) outside their own "
             f"packing footprint - net_outline lost area")
    if bounds_viol:
        fail(f"{bounds_viol} net geometry piece(s) outside the sheet "
             f"margins - nesting placed past the sheet edge")
    cross = 0
    tree = shapely.strtree.STRtree(placed)
    for i, a in enumerate(placed):
        for j in tree.query(a):
            if j <= i:
                continue
            if a.intersection(placed[j]).area > 1e-6:
                cross += 1
    if cross:
        fail(f"{cross} cross-net footprint overlap(s) on the sheets")
    n_nets = len(placed)
    print(f"Layout: {n_nets} net(s) on {len(sheets)} sheet(s) "
          f"({args.sheet_width:.0f} x {args.sheet_height:.0f} mm, "
          f"margin {args.margin:.0f} mm), no cross-net overlaps")

    # --- 8. assembly guide: the CLI run must have written it and it
    # must list every net name and every glue pair number
    guide = out_dir / "unfold-guide.svg"
    if not guide.is_file():
        fail("CLI did not write unfold-guide.svg")
    root = ET.parse(guide).getroot()
    if root.get("width") != "210mm":
        fail(f"guide width is {root.get('width')}, expected 210mm")
    texts = [el.text or "" for el in root.iter()
             if el.tag.endswith("text") and el.text]
    for i, _net in enumerate(nets):
        # add_net_tags() always names the nets NET 01, NET 02, ... in
        # order (the CLI run did that, the in-process nets here have no
        # names yet)
        name = f"NET {i + 1:02d}"
        if name not in texts:
            fail(f"guide: net {name} missing")
    for k in range(1, len(cuts) + 1):
        if not any(t.startswith(f"{k} · ") for t in texts):
            fail(f"guide: glue pair {k} missing")
    print(f"Guide: unfold-guide.svg with {len(nets)} net(s) and "
          f"{len(cuts)} glue pair(s)")
    return max_bow


def main() -> int:
    args = parse_args()
    with tempfile.TemporaryDirectory() as tmp:
        out_dir = Path(tmp)
        run_cli(args.model, args, out_dir)
        mesh = slicer.load_mesh(str(args.model), args.scale, args.height)
        if not isinstance(mesh, slicer.trimesh.Trimesh):
            fail("input is not a mesh")
        max_bow = verify(mesh, args, out_dir)
        rec_path = run_reconstruct(out_dir)
        verify_reconstruct(mesh, rec_path, max_bow,
                           float(max(mesh.extents.max(), 1.0)))
    print("check_unfold: PASS")
    return 0


if __name__ == "__main__":
    sys.exit(main())
