#!/usr/bin/env python3
"""Mesh unfolding: cut a low-poly shell into a foldable 2D net (papercraft).

Mode --unfold turns a watertight low-poly mesh into laser-cuttable sheets
(the papercraft / Pepakura approach, as opposed to the stacked and
interlock slice modes): the surface is cut along a minimal set of edges
and every flat piece is laid out in the plane.

How the unfolding works:

* Coplanar neighbouring triangles are merged into facet groups (default;
  --unfold-no-merge keeps every triangle separate). Fewer, larger facets
  mean cleaner nets with less fold and glue work.
* The facet adjacency graph is weighted by the length of the shared
  edges; a maximum spanning tree keeps the LONG joints foldable, so the
  total cut length is minimal (the classic papercraft heuristic).
* Every facet is flattened RIGIDLY: each facet projects exactly onto its
  own plane, and the tree is walked breadth-first, rotating each child
  facet into the plane of its already-placed parent around the shared
  edge. No distortion, exact angles - the net folds back into the
  original shape by construction.
* Fold lines (mountain/valley later), tabs and edge numbering are added
  by later steps; this module currently exports plain SVG sheets with
  facet outlines and dashed fold lines.

Shared infrastructure (mesh loading, CLI, sheets, colours, i18n) comes
from slicer; every unfold-specific decision lives in this module.
"""

from __future__ import annotations

import json
import math
import os
import sys
from collections import deque
from dataclasses import dataclass, field

import numpy as np
import trimesh
from shapely.affinity import affine_transform as _affine
from shapely.geometry.base import BaseGeometry
from shapely.geometry import LineString, MultiPolygon, Point, Polygon
from shapely.ops import unary_union
from shapely.strtree import STRtree
import shapely
import shapely.prepared

import slicer  # shared infrastructure; late import keeps CLI startup lean

# gettext placeholder, replaced by _setup_lang() at entry points (same
# pattern as interlock.py - see the comment there for the __main__
# dual-import rationale)
_ = str


def _setup_lang(lang: str | None) -> None:
    """Install the translator into slicer AND this module (same catalog)."""
    slicer.setup_i18n(lang)
    global _
    _ = slicer._


# ---------------------------------------------------------------------------
# facet construction
# ---------------------------------------------------------------------------


@dataclass
class Facet:
    """One flat piece of the surface: a merged group of coplanar faces.

    normal/origin define the facet plane; loops are vertex-index rings of
    the boundary. poly is the facet's local 2D projection (u, v
    coordinates in the plane) as a shapely polygon.
    """
    fid: int
    normal: np.ndarray          # unit normal of the facet plane
    origin: np.ndarray          # a point on the facet plane
    u: np.ndarray               # plane basis vector 1
    v: np.ndarray               # plane basis vector 2
    loops: list                 # list of np arrays of vertex indices
    poly: Polygon               # local 2D polygon
    area: float

    def local2d(self, points) -> np.ndarray:
        """Project 3D points (..., 3) into this facet's local 2D frame."""
        rel = np.asarray(points, dtype=float) - self.origin
        return np.stack([rel @ self.u, rel @ self.v], axis=-1)


def _plane_frame(normal: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Stable in-plane basis (u, v) for a unit normal: u is the projection
    of global +X onto the plane, falling back to +Y when degenerate."""
    helper = np.array([1.0, 0.0, 0.0])
    if abs(float(normal @ helper)) > 0.9:
        helper = np.array([0.0, 1.0, 0.0])
    u = helper - normal * float(normal @ helper)
    u /= np.linalg.norm(u)
    v = np.cross(normal, u)
    return u, v


def _boundary_loops(edge_pairs) -> list[np.ndarray]:
    """Order undirected boundary edges (k, 2) vertex indices into closed
    vertex rings. Simple manifold boundaries give clean rings; pinch
    vertices (degree > 2) are walked greedily."""
    adj: dict[int, list[int]] = {}
    for a, b in np.asarray(edge_pairs):
        adj.setdefault(int(a), []).append(int(b))
        adj.setdefault(int(b), []).append(int(a))
    used: set[tuple[int, int]] = set()   # undirected edges already walked
    loops = []
    for start in adj:
        cur, prev = start, None
        loop = []
        while True:
            loop.append(cur)
            nxt = None
            for cand in adj[cur]:
                edge = (min(cur, cand), max(cur, cand))
                if edge in used or (cand == prev and len(adj[cur]) > 1):
                    continue
                nxt = cand
                used.add(edge)
                break
            if nxt is None:
                break
            prev, cur = cur, nxt
            if cur == start:
                break
        if len(loop) >= 3:
            loops.append(np.array(loop, dtype=np.int64))
    return loops


def _polygon_from_loops(polys: list[Polygon]) -> Polygon | None:
    """Combine boundary rings of one facet into a polygon with holes:
    each ring becomes either a shell or a hole of a shell containing it."""
    flat: list[Polygon] = []
    for p in polys:
        if not p.is_valid:
            # a bowtie ring splits into parts - buffer(0) is the classic
            # repair, but it may return a MultiPolygon
            p = p.buffer(0)
        if p.is_empty:
            continue
        if p.geom_type == "MultiPolygon":
            flat.extend(p.geoms)
        elif p.geom_type == "Polygon":
            flat.append(p)
    polys = flat
    if not polys:
        return None
    order = sorted(range(len(polys)), key=lambda i: polys[i].area,
                   reverse=True)
    shell_of: dict[int, int] = {}
    for pos, i in enumerate(order):
        # the first (largest) already-placed ring containing this one wins
        for j in order[:pos]:
            if polys[j].covers(polys[i]):
                shell_of[i] = j
                break
    parts: list[Polygon] = []
    for i in order:
        if i in shell_of:
            continue
        holes = [polys[j].exterior for j in order if shell_of.get(j) == i]
        parts.append(Polygon(polys[i].exterior, holes))
    if len(parts) == 1:
        return parts[0]
    # A facet whose boundary splits into several disjoint outer rings is
    # rare but possible (wrap-around geometry); keep it as its union so
    # no face gets lost.
    return _union_all(parts)


def build_facets(mesh: trimesh.Trimesh, merge: bool = True):
    """Group the mesh faces into flat facet pieces with local 2D frames.

    Returns (facets, face2facet) - face2facet maps every face index to
    its facet, so the partition is provably complete.
    """
    if merge:
        # trimesh merges faces whose normals differ by less than its facet
        # threshold; singleton faces may be dropped by that detection and
        # are re-added below so the partition stays complete.
        groups = [[int(f) for f in g] for g in mesh.facets]
    else:
        groups = []
    covered = {f for g in groups for f in g}
    for f in range(len(mesh.faces)):
        if f not in covered:
            groups.append([f])

    facets: list[Facet] = []
    face2facet = np.empty(len(mesh.faces), dtype=np.int64)
    for fid, face_ids in enumerate(groups):
        face_ids = np.asarray(face_ids, dtype=np.int64)
        face2facet[face_ids] = fid
        corners = mesh.vertices[np.unique(mesh.faces[face_ids])]
        normal = mesh.face_normals[face_ids].mean(axis=0)
        norm = np.linalg.norm(normal)
        if norm < 1e-12:
            # Opposing normals cancel (degenerate group) - fall back to
            # the first face's normal.
            normal = mesh.face_normals[face_ids[0]]
        else:
            normal = normal / norm
        origin = corners.mean(axis=0)
        u, v = _plane_frame(normal)
        # Boundary edges of the facet: edges used by only ONE of the
        # facet's own faces. Computed locally instead of trusting
        # mesh.facets_boundary, which trimesh derives in a separate
        # re-computation that can disagree in length and order with
        # mesh.facets on larger meshes.
        fedges = mesh.faces[face_ids][:, [[0, 1], [1, 2], [2, 0]]]
        fedges = np.sort(fedges.reshape(-1, 2), axis=1)
        uniq, counts = np.unique(fedges, axis=0, return_counts=True)
        loops = _boundary_loops(uniq[counts == 1])
        loop_polys = []
        for loop in loops:
            pts = mesh.vertices[loop]
            rel = pts - origin
            loop_polys.append(Polygon(np.stack([rel @ u, rel @ v], axis=-1)))
        poly = _polygon_from_loops(loop_polys)
        if poly is None or poly.is_empty:
            # typical for photogrammetry scans: holes, non-manifold
            # edges or a self-intersecting facet projection
            raise SystemExit(
                f"facet {fid}: boundary loops could not be polygonized "
                "(self-intersecting facet projection - the mesh likely "
                "has holes or non-manifold edges; repair the mesh first, "
                "e.g. with Blender's 3D-Print toolbox)")
        facets.append(Facet(fid=fid, normal=normal, origin=origin, u=u, v=v,
                            loops=loops, poly=poly, area=poly.area))
    return facets, face2facet


# ---------------------------------------------------------------------------
# cut selection: maximum spanning tree over the facet adjacency
# ---------------------------------------------------------------------------

class _UnionFind:
    def __init__(self, n: int):
        self.parent = list(range(n))

    def find(self, x: int) -> int:
        while self.parent[x] != x:
            self.parent[x] = self.parent[self.parent[x]]
            x = self.parent[x]
        return x

    def union(self, a: int, b: int) -> bool:
        ra, rb = self.find(a), self.find(b)
        if ra == rb:
            return False
        self.parent[rb] = ra
        return True


def facet_connections(mesh: trimesh.Trimesh, face2facet: np.ndarray) -> list:
    """All edges shared by two DIFFERENT facets.

    Returns a list of (fid_a, fid_b, vi, vj, length); two facets may
    share several edges - each is listed separately, which lets the
    spanning tree fold along one and cut the other.
    """
    adj_faces = mesh.face_adjacency            # (n, 2) face index pairs
    adj_edges = mesh.face_adjacency_edges      # (n, 2) shared vertex pairs
    connections = {}
    for (fa, fb), (vi, vj) in zip(adj_faces, adj_edges):
        ida, idb = int(face2facet[fa]), int(face2facet[fb])
        if ida == idb:
            continue                           # interior to one facet
        key = (min(ida, idb), max(ida, idb), min(vi, vj), max(vi, vj))
        if key in connections:
            continue
        length = float(np.linalg.norm(mesh.vertices[vi] - mesh.vertices[vj]))
        connections[key] = (ida, idb, int(vi), int(vj), length)
    return list(connections.values())


def select_cuts(connections: list) -> tuple[list, list]:
    """Choose the fold edges with a maximum spanning tree: keeping the
    longest shared edges foldable minimises the total cut length.

    Returns (folds, cuts) - each a list of (fid_a, fid_b, vi, vj).
    """
    ordered = sorted(connections, key=lambda c: c[4], reverse=True)
    nodes = {c[0] for c in connections} | {c[1] for c in connections}
    uf = _UnionFind(max(nodes) + 1 if nodes else 0)
    folds, cuts = [], []
    for ida, idb, vi, vj, _length in ordered:
        if uf.union(ida, idb):
            folds.append((ida, idb, vi, vj))
        else:
            cuts.append((ida, idb, vi, vj))
    return folds, cuts


# ---------------------------------------------------------------------------
# rigid flattening
# ---------------------------------------------------------------------------


@dataclass
class Net:
    """One connected unfolded piece."""
    facets: list[int] = field(default_factory=list)
    polys: dict[int, Polygon] = field(default_factory=dict)   # fid -> 2D
    # fold lines in the net frame: ((x1, y1), (x2, y2), kind) with kind
    # "mountain" or "valley" seen from the OUTSIDE of the model (the
    # net is consistently viewed from the outward-normal side)
    folds: list = field(default_factory=list)
    placement: dict[int, tuple] = field(default_factory=dict)  # fid -> (R, t)
    overlap: float = 0.0        # self-overlap area accumulated while placing
    # glue tabs: (fid, tab polygon, attachment segment, edge number,
    # fold kind of the attachment base, tab number placement). The
    # base is a FOLD, not a cut: the tab stays attached to its net
    # there and folds along it, so the laser must skip the base and
    # score it instead. The tab number placement is
    # ((x, y), angle, size) when the pair number fits on the tab
    # (Pepakura style) or None when the tab is too small - the
    # number then lives on the partner edge only.
    tabs: list = field(default_factory=list)
    # numbered glue edges: (fid, segment, number, text position, text
    # angle in degrees) - tabless pairs mark both of their edges with
    # the same number; tabbed pairs carry the number on the tab and
    # only here on the partner edge. The label is rotated parallel to
    # its edge
    edge_numbers: list = field(default_factory=list)
    # display name of the net ("NET 01", "NET 02", ...), assigned by
    # add_net_tags(); always set (also exported to unfold-meta.json)
    name: str = ""
    # orientation/label tag placed inside the net: (x, y, size, name_text,
    # side_msgid, name_inside, mark_inside) with (x, y) the tag centre in
    # the net frame, name_text the net name to print ("" = off), side_msgid
    # the gettext msgid of the orientation side word ("" = off) and the two
    # inside flags requesting MIRRORED rendering (engraved on the inside of
    # the folded model); None = no fitting spot was found (graceful skip)
    tag: tuple | None = None
    # leader lines for numbers printed OUTSIDE their facet (sliver
    # facets with no inward room): ((x1, y1), (x2, y2)) in the net
    # frame, from the number's centre to its edge midpoint - a thin
    # engraved line that tells the builder which edge the number
    # belongs to; empty when every number found room inside its facet
    # (or when leader lines are switched off)
    leaders: list = field(default_factory=list)
    # edge numbers dropped entirely because not even the outside
    # fallback found a clear spot (tiny, densely labelled nets); the
    # glue pairs stay complete in the assembly guide, the number is
    # just missing on the sheet
    omitted_numbers: int = 0

    def transform(self, fid: int, pts) -> np.ndarray:
        """Map local 2D points of facet fid into the net frame."""
        rot, trans = self.placement[fid]
        pts = np.asarray(pts, dtype=float)
        return pts @ rot.T + trans

    def bounds(self) -> tuple:
        """Bounding box (minx, miny, maxx, maxy) of facets AND tabs."""
        boxes = [p.bounds for p in self.polys.values()]
        boxes += [t[1].bounds for t in self.tabs]
        stacked = np.array(boxes, dtype=float)
        return (float(stacked[:, 0].min()), float(stacked[:, 1].min()),
                float(stacked[:, 2].max()), float(stacked[:, 3].max()))


def shapely_transform(poly: Polygon, rot: np.ndarray,
                      trans: np.ndarray) -> Polygon:
    """Apply a rigid 2D transform (p -> R p + t) to a shapely polygon,
    preserving interior rings."""
    # shapely's affine_transform takes [a, b, c, d, xoff, yoff] with
    # x' = a*x + b*y + xoff, y' = c*x + d*y + yoff.
    return _affine(poly, [rot[0, 0], rot[0, 1], rot[1, 0], rot[1, 1],
                          trans[0], trans[1]])


def _rigid_map(src_a, src_b, dst_a, dst_b) -> tuple[np.ndarray, np.ndarray]:
    """Rigid 2D transform (R, t) mapping src_a -> dst_a, src_b -> dst_b."""
    d_src = np.asarray(src_b, float) - np.asarray(src_a, float)
    d_dst = np.asarray(dst_b, float) - np.asarray(dst_a, float)
    len_src = float(np.linalg.norm(d_src))
    len_dst = float(np.linalg.norm(d_dst))
    if len_src < 1e-9 or len_dst < 1e-9:
        raise SystemExit("degenerate fold edge (zero length)")
    # A rigid map cannot change the edge length; the accumulated
    # coordinates come from the same 3D edge, so any difference is pure
    # float noise - but guard it anyway so drift cannot hide. STL stores
    # vertices as float32: for large models the storage error alone is
    # up to ~1e-4 relative on short edges (e.g. 1.29 mm edge on a
    # 300 mm model: two vertex errors of ~3e-5 mm each), so the guard
    # must stay well above that while still catching real drift.
    if abs(len_src - len_dst) > 1e-4 * max(1.0, len_src):
        raise SystemExit(
            f"fold edge length mismatch: {len_src:.6f} vs {len_dst:.6f}")
    d_src = d_src / len_src
    d_dst = d_dst / len_dst
    cos = float(d_src @ d_dst)
    sin = float(d_src[0] * d_dst[1] - d_src[1] * d_dst[0])
    rot = np.array([[cos, -sin], [sin, cos]])
    trans = np.asarray(dst_a, float) - rot @ np.asarray(src_a, float)
    return rot, trans


def _fold_kind(parent: Facet, child: Facet) -> str:
    """Mountain/valley of a shared edge seen from OUTSIDE the model: a
    convex edge (the child facet's centre lies BEHIND the parent's
    plane, like every cube corner) folds as a mountain. Convexity is a
    property of the facet pair, not of the direction the tree was
    walked - both roles agree on it."""
    convex = float(parent.normal @ (child.origin - parent.origin)) < 0
    return "mountain" if convex else "valley"


def flatten_component(root_fid: int, facets: list[Facet],
                      fold_map: dict[int, list[tuple]],
                      vertices: np.ndarray) -> Net:
    """Rigidly unfold one connected component of the spanning forest.

    fold_map: facet fid -> list of (other_fid, vi, vj) tree edges. The
    child facet is placed on the free side of the shared edge (opposite
    the already-placed side); of the two possible rigid maps the one
    with less overlap against the placed facets wins.
    """
    net = Net()
    root = facets[root_fid]
    net.placement[root_fid] = (np.eye(2), np.zeros(2))
    net.facets.append(root_fid)
    net.polys[root_fid] = root.poly
    # Placed pieces are kept as a flat list with a vectorized bounding
    # box index. Overlap queries only touch pieces whose bbox intersects
    # the candidate bbox - accumulating a running unary_union instead
    # degrades to O(n^2) with ever more complex geometry on large nets.
    placed: list[Polygon] = [root.poly]
    placed_bounds = np.array([root.poly.bounds], dtype=float)

    queue = deque([root_fid])
    while queue:
        parent_fid = queue.popleft()
        for other_fid, vi, vj in fold_map.get(parent_fid, []):
            if other_fid in net.placement:
                continue
            parent, child = facets[parent_fid], facets[other_fid]
            edge_pts = vertices[[vi, vj]]
            # shared edge: parent side in its accumulated net frame,
            # child side in the child's local frame
            pa = net.transform(parent_fid, parent.local2d(edge_pts))
            cl = child.local2d(edge_pts)
            best = None
            for src_a, src_b in ((cl[0], cl[1]), (cl[1], cl[0])):
                rot, trans = _rigid_map(src_a, src_b, pa[0], pa[1])
                cand_poly = shapely_transform(child.poly, rot, trans)
                cb = cand_poly.bounds
                # bbox prefilter: only test placed pieces whose bounding
                # box intersects the candidate's
                mask = ((cb[0] < placed_bounds[:, 2])
                        & (cb[2] > placed_bounds[:, 0])
                        & (cb[1] < placed_bounds[:, 3])
                        & (cb[3] > placed_bounds[:, 1]))
                overlap = 0.0
                for idx in np.nonzero(mask)[0]:
                    overlap += cand_poly.intersection(
                        placed[idx]).area
                if best is None or overlap < best[0]:
                    best = (overlap, rot, trans, cand_poly)
            overlap, rot, trans, cand_poly = best
            net.overlap += overlap
            net.placement[other_fid] = (rot, trans)
            net.facets.append(other_fid)
            net.polys[other_fid] = cand_poly
            placed.append(cand_poly)
            placed_bounds = np.vstack([placed_bounds, [cand_poly.bounds]])
            # fold line: the shared edge in the net frame; both sides map
            # it onto the same segment by construction. Mountain/valley
            # is decided in 3D with the outward normals: a convex edge
            # (the child facet's centre lies BEHIND the parent's plane,
            # like every cube corner) folds as a mountain when the
            # printed/outside side stays outwards.
            seg = net.transform(other_fid, cl)
            net.folds.append((tuple(seg[0]), tuple(seg[1]),
                              _fold_kind(parent, child)))
            queue.append(other_fid)
    return net


def _overlap_budget(net: Net, max_overlap: float,
                    max_overlap_mm: float) -> float:
    """Effective self-overlap budget of one net (mm^2).

    The smaller of the percentage of the net's own area and the
    absolute mm^2 cap: a pure percentage lets huge nets hide enormous
    double coverage (observed: teardrop-hollow kept 2275 mm^2 of
    uncuttable overlap because 1 % of its 0.75 m^2 net is ~7500 mm^2;
    physically every piece must be cuttable, so the cap wins)."""
    return min(max_overlap * sum(p.area for p in net.polys.values()),
               max_overlap_mm)


def _net_conflicts(net: Net) -> list:
    """Exact self-overlap pairs of a net: (area, fid_a, fid_b), area > 0.

    The bbox index (STRtree) keeps this fast even for nets with
    thousands of facets; only genuinely overlapping pairs pay for an
    intersection test. Two cheap filters cut that set down further:
    pairs whose bounding boxes barely overlap cannot exceed the area
    threshold, and the surviving intersections are computed batched
    (one vectorized shapely call per facet) instead of one Python call
    per pair.
    """
    fids = list(net.polys)
    geoms = [net.polys[f] for f in fids]
    tree = STRtree(geoms)
    conflicts: list = []
    for i, fid in enumerate(fids):
        g = geoms[i]
        gx0, gy0, gx1, gy1 = g.bounds
        cand = [int(j) for j in tree.query(g) if int(j) > i]
        if not cand:
            continue
        # the intersection area can never exceed the bbox overlap area,
        # so pairs below the threshold are decided without GEOS
        cand = [j for j in cand
                if (min(gx1, geoms[j].bounds[2]) - max(gx0, geoms[j].bounds[0]))
                * (min(gy1, geoms[j].bounds[3]) - max(gy0, geoms[j].bounds[1]))
                > 1e-6]
        if not cand:
            continue
        # scalar first: GEOS overlay is argument-order dependent for
        # nearly-degenerate inputs, and the old pair loop evaluated
        # g.intersection(other) - keep that exact order so the greedy
        # reduction makes identical decisions
        areas = shapely.area(shapely.intersection(
            g, np.array([geoms[j] for j in cand], dtype=object)))
        for j, area in zip(cand, areas):
            if area > 1e-6:
                conflicts.append((float(area), fid, fids[j]))
    return conflicts


def _rebuild_net_folds(net: Net, facets: list[Facet], folds: list,
                       vertices: np.ndarray) -> None:
    """Recompute net.folds (geometry + kind) from the net's tree.

    Used after a net was split: the surviving fold edges are exactly
    the global folds with both ends inside the net; a tree walk from
    the net's root re-derives each fold's net-frame segment and its
    mountain/valley kind (convexity of the facet pair - orientation
    independent).
    """
    net.folds = []
    fids = set(net.facets)
    adj: dict[int, list] = {}
    for ida, idb, vi, vj in folds:
        if ida in fids and idb in fids:
            adj.setdefault(ida, []).append((idb, vi, vj))
            adj.setdefault(idb, []).append((ida, vi, vj))
    root = net.facets[0]
    seen = {root}
    queue = deque([root])
    while queue:
        cur = queue.popleft()
        for other, vi, vj in adj.get(cur, ()):
            if other in seen:
                continue
            seen.add(other)
            child = facets[other]
            seg = net.transform(other, child.local2d(vertices[[vi, vj]]))
            net.folds.append((tuple(seg[0]), tuple(seg[1]),
                              _fold_kind(facets[cur], child)))
            queue.append(other)


def _split_net_at_fold(net: Net, fold_edge: tuple, side_root: int,
                       facets: list[Facet], folds: list, cuts: list,
                       vertices: np.ndarray) -> Net:
    """Demote `fold_edge` (a fold of `net`) into an extra cut and carve
    the fold-tree component of `net` that contains `side_root` off as
    a NEW net (returned; `net` keeps the rest of the facets).

    The demoted fold lands in the global `cuts` list (a new glue pair
    for the annotation pass). The new net keeps its already-flattened
    geometry (rigid placements stay valid), only re-anchored at the
    origin for tidy packing bounds; both nets' fold lists are rebuilt
    from the updated global fold list. Shared by reduce_overlap (flat
    splits) and the blocked-tab split of unfold_mesh.
    """
    folds.remove(fold_edge)
    cuts.append(fold_edge)
    fids = set(net.facets)
    adj: dict[int, list[int]] = {}
    for a, b, _vi, _vj in folds:
        if a in fids and b in fids:
            adj.setdefault(a, []).append(b)
            adj.setdefault(b, []).append(a)
    side: list = []
    seen = {side_root}
    queue = deque([side_root])
    while queue:
        cur = queue.popleft()
        side.append(cur)
        for other in adj.get(cur, ()):
            if other not in seen:
                seen.add(other)
                queue.append(other)
    new = Net()
    move = None
    for fid in side:
        poly = net.polys[fid]
        if move is None:
            b = poly.bounds
            move = np.array([-b[0], -b[1]])
        rot, trans = net.placement[fid]
        new.polys[fid] = shapely_transform(poly, np.eye(2), move)
        new.placement[fid] = (rot, trans + move)
        new.facets.append(fid)
    for fid in side:
        del net.polys[fid]
        del net.placement[fid]
    net.facets = [f for f in net.facets if f not in seen]
    _rebuild_net_folds(net, facets, folds, vertices)
    _rebuild_net_folds(new, facets, folds, vertices)
    return new


def reduce_overlap(nets: list[Net], facets: list[Facet], folds: list,
                   cuts: list, vertices: np.ndarray, max_overlap: float,
                   max_overlap_mm: float = 100.0,
                   max_iter: int = 200) -> int:
    """Convert fold edges into extra cuts until the nets lie flat.

    A single spanning tree cannot flatten strongly curved surfaces
    without self-overlap: some surface regions land on top of each
    other. Cutting ONE more fold edge splits the net into two
    independently laid pieces and removes every overlap pair whose
    tree path crossed that edge.

    Greedy loop: score the candidate fold edges of the worst net by
    the total area of the overlap pairs they separate (the tree paths
    of the largest pairs are traced), cut the best-scoring edge,
    repeat until EVERY net's overlap is below its budget (the smaller
    of max_overlap - a fraction of that net's own area - and the
    absolute max_overlap_mm cap, see _overlap_budget) or no
    overlapping pair is left. Every extra cut
    later becomes a glued joint (tabs + edge numbers), so fewer,
    well-chosen cuts matter.

    Returns the number of extra cuts. Each iteration removes one fold
    edge, so the loop always terminates.
    """
    n_extra = 0
    # conflict lists are cached across iterations: a cut only splits one
    # net into two, and every other net's polygons are untouched, so
    # recomputing all of them after every cut would be pure waste - only
    # the moved side pays for one fresh pass (see the split below)
    conflicts = {id(net): _net_conflicts(net) for net in nets}
    for _ in range(max_iter):

        def _excess(net: Net) -> float:
            # overlap area above this net's personal budget; every
            # piece must be physically cuttable, so the check is per
            # net - a global sum would let one badly folded net hide
            # behind all the clean ones
            total = sum(a for a, _, _ in conflicts[id(net)])
            return total - _overlap_budget(net, max_overlap,
                                           max_overlap_mm)

        # dust-level overlap (sub-mm^2 slivers) never justifies a cut
        if all(_excess(net) <= 1e-3 for net in nets):
            break
        # split the net that overshoots its budget the most first
        net = max(nets, key=_excess)
        conf = conflicts[id(net)]
        fids = set(net.facets)
        net_folds = [f for f in folds if f[0] in fids and f[1] in fids]
        if not net_folds:
            break        # nothing left to split (should not happen)
        adj: dict[int, list] = {}
        for k, (ida, idb, _vi, _vj) in enumerate(net_folds):
            adj.setdefault(ida, []).append((idb, k))
            adj.setdefault(idb, []).append((ida, k))
        # score fold edges by the overlap area of the conflict pairs
        # they separate; tracing only the largest pairs keeps this
        # cheap while still pointing at the congested region
        weight: dict[int, float] = {}
        for area, fa, fb in sorted(conf, reverse=True)[:32]:
            prev = {fa: None}
            queue = deque([fa])
            while queue and fb not in prev:
                cur = queue.popleft()
                for other, k in adj.get(cur, ()):
                    if other not in prev:
                        prev[other] = (cur, k)
                        queue.append(other)
            if fb not in prev:
                continue     # pair lives in different nets already
            node = fb
            while prev[node] is not None:
                node, k = prev[node]
                weight[k] = weight.get(k, 0.0) + area
        if not weight:
            break
        best_k = max(weight, key=lambda k: weight[k])
        edge = net_folds[best_k]
        # the component on the idb side becomes its own net: it keeps
        # its already-flattened geometry (rigid placements stay valid),
        # only re-anchored at the origin for tidy packing bounds
        new = _split_net_at_fold(net, edge, idb, facets, folds, cuts,
                                 vertices)
        seen = set(new.facets)
        # the kept side's polygons are untouched, so its cached conflict
        # list stays exact; the moved side is re-anchored, and translating
        # coordinates rounds them, so its list is recomputed fresh -
        # cross pairs are simply gone (they now live in different nets)
        conf_old = conf
        conflicts[id(net)] = [(a, fa, fb) for a, fa, fb in conf_old
                              if fa not in seen and fb not in seen]
        conflicts[id(new)] = _net_conflicts(new)
        nets.append(new)
        n_extra += 1
    # report the exact residual overlap instead of the BFS running sum
    for net in nets:
        net.overlap = sum(a for a, _, _ in _net_conflicts(net))
    return n_extra


# blocked-tab net splits are capped: every split adds a glue pair and
# one more net, so beyond this many the remaining blocked pairs keep
# their number and glue edge-to-edge (documented in the assembly guide)
_MAX_TAB_SPLITS = 10


def _split_for_blocked_pair(net: Net, ida: int, idb: int, seg: tuple,
                            facets: list[Facet], folds: list, cuts: list,
                            vertices: np.ndarray) -> Net | None:
    """Split `net` at the fold-tree edge nearest the blocked glue pair.

    A pair whose tab ladder failed on both sides lives inside ONE net:
    its two edges face each other across the net's own geometry (slot,
    doubled-back boundary), so no tab has room. Demoting the fold
    closest to the blocked edge (net-frame midpoint distance) splits
    the net exactly there - the two sides land in different nets that
    are nested apart later, and the re-annotation gives every pair of
    the split its tab back. Returns the carved-off net, or None when
    no fold path connects the pair (already in different nets).
    """
    fids = set(net.facets)
    adj: dict[int, list[tuple[int, tuple]]] = {}
    for e in folds:
        a, b, _vi, _vj = e
        if a in fids and b in fids:
            adj.setdefault(a, []).append((b, e))
            adj.setdefault(b, []).append((a, e))
    if ida not in adj or idb not in adj:
        return None
    prev: dict[int, tuple] = {ida: None}
    queue = deque([ida])
    while queue and idb not in prev:
        cur = queue.popleft()
        for other, e in adj.get(cur, ()):
            if other not in prev:
                prev[other] = (cur, e)
                queue.append(other)
    if idb not in prev:
        return None
    # score the path folds by the distance from their net-frame
    # midpoint to the blocked edge; the nearest one splits "exactly
    # there", the child side (away from ida) is carved off
    blocked_mid = (np.asarray(seg[0], dtype=float)
                   + np.asarray(seg[1], dtype=float)) / 2.0
    best: tuple | None = None
    node = idb
    while prev[node] is not None:
        parent, e = prev[node]
        loc = facets[e[0]].local2d(vertices[[e[2], e[3]]])
        pts = net.transform(e[0], loc)
        mid = (np.asarray(pts[0]) + np.asarray(pts[1])) / 2.0
        d = float(np.linalg.norm(mid - blocked_mid))
        if best is None or d < best[0]:
            best = (d, e, node)
        node = parent
    _d, fold_edge, child = best
    return _split_net_at_fold(net, fold_edge, child, facets, folds,
                              cuts, vertices)


def unfold_mesh(mesh: trimesh.Trimesh, merge: bool = True,
                max_overlap: float = 0.01,
                max_overlap_mm: float = 100.0,
                net_labels_mode: str = "outside",
                orient_marks_mode: str = "outside",
                leader_lines: bool = True):
    """Full pipeline: facets -> spanning tree -> nets (-> extra cuts).

    max_overlap: allowed self-overlap as a fraction of the net area;
    more fold edges are converted to cuts until the nets stay below
    the effective budget - the smaller of this fraction and the
    absolute max_overlap_mm cap (0 as fraction disables the extra
    cuts). net_labels_mode / orient_marks_mode / leader_lines
    configure the unified annotation pass (see add_tabs_and_numbers).

    Returns (facets, nets, folds, cuts, face2facet, extra_cuts) where
    extra_cuts is a (overlap_cuts, blocked_tab_splits) tuple - both are
    fold->cut conversions, the first for flatness, the second so
    blocked glue pairs get their tab room.
    """
    facets, face2facet = build_facets(mesh, merge=merge)
    connections = facet_connections(mesh, face2facet)
    folds, cuts = select_cuts(connections)

    fold_map: dict[int, list[tuple]] = {}
    for ida, idb, vi, vj in folds:
        fold_map.setdefault(ida, []).append((idb, vi, vj))
        fold_map.setdefault(idb, []).append((ida, vi, vj))

    # connected components of the spanning forest = the nets
    uf = _UnionFind(len(facets))
    for ida, idb, _vi, _vj in folds:
        uf.union(ida, idb)
    nets: list[Net] = []
    seen: set[int] = set()
    for fac in facets:
        root = uf.find(fac.fid)
        if root in seen:
            continue
        seen.add(root)
        nets.append(flatten_component(root, facets, fold_map,
                                      mesh.vertices))
    n_extra = 0
    if max_overlap > 0:
        n_extra = reduce_overlap(nets, facets, folds, cuts,
                                 mesh.vertices, max_overlap,
                                 max_overlap_mm)
    # blocked glue pairs (no tab fit on either side) split their net:
    # the pair's sides land in different nets that are nested apart,
    # and the re-annotation gives every separated pair its tab. Each
    # round re-annotates everything from scratch (the annotation pass
    # is idempotent), so the final state is always consistent
    n_splits = 0
    while True:
        blocked = add_tabs_and_numbers(
            nets, facets, cuts, mesh.vertices, net_labels_mode,
            orient_marks_mode, leader_lines)
        if not blocked or n_splits >= _MAX_TAB_SPLITS:
            break
        net_of = {fid: net for net in nets for fid in net.facets}
        splits = 0
        for _number, ida, idb, vi, vj in blocked:
            if n_splits >= _MAX_TAB_SPLITS:
                break
            net = net_of.get(ida)
            if net is None or net is not net_of.get(idb):
                continue     # already different nets: nothing to split
            loc = facets[ida].local2d(mesh.vertices[[vi, vj]])
            seg = net.transform(ida, loc)
            new_net = _split_for_blocked_pair(
                net, ida, idb, seg, facets, folds, cuts, mesh.vertices)
            if new_net is None:
                continue
            nets.append(new_net)
            n_splits += 1
            splits += 1
            net_of = {fid: n for n in nets for fid in n.facets}
        if not splits:
            break    # nothing splittable: the pairs stay tabless
    return facets, nets, folds, cuts, face2facet, (n_extra, n_splits)


# ---------------------------------------------------------------------------
# glue tabs and edge numbering (Pepakura style)
# ---------------------------------------------------------------------------

TAB_DEPTH = 5.0     # tab depth in mm (configurable options come later)
TAB_MIN_EDGE = 4.0  # skip tabs on shorter cut edges (nothing to glue on)

# tab shrink steps of the collision ladder: a tab that would overlap
# another tab or a foreign facet of its own net first moves to the
# other side of its edge, then shrinks its base to 75 % and 50 %, and
# is dropped only when even the smallest variant does not fit
_TAB_BASE_SCALES = (1.0, 0.75, 0.5)

# tabs closer than this overlap area are colliding (anything below is
# pixel-noise from floating point touches along shared corners)
_TAB_COLLISION_AREA = 0.01  # mm^2

# minimum distance in mm between a tab BODY and any foreign cut
# geometry (other facets, other tabs): the laser kerf (~0.1-0.2 mm)
# fuses cut lines that touch or run too close, and a tab lying over a
# facet would force a cut through the actual surface - so a tab that
# cannot keep this clearance is moved by the ladder or dropped
TAB_CLEARANCE = 1.0  # mm

# the own-facet clearance probe ignores a band of this width around
# the attachment edge (the tab necessarily starts there); the extra
# 0.25 mm margin keeps the straight-boundary case safely above the
# clearance (the 45 degree bevel rises exactly `band - clearance`... at
# the band's edge, so the measured distance stays strictly above it)
_TAB_ATTACH_BAND = TAB_CLEARANCE + 0.25


def _outward_dir(poly: Polygon, p1: np.ndarray, p2: np.ndarray) -> np.ndarray:
    """Unit vector perpendicular to the segment p1-p2 pointing AWAY from
    the polygon (into the free half plane next to the edge)."""
    d = (p2 - p1)
    length = float(np.linalg.norm(d))
    if length < 1e-9:
        return np.array([0.0, 1.0])
    d /= length
    mid = (p1 + p2) / 2.0
    for cand in (np.array([-d[1], d[0]]), np.array([d[1], -d[0]])):
        # probe a point slightly outside the edge on this side
        if not poly.covers(Point(mid + cand * max(1e-3, length * 1e-4))):
            return cand
    # degenerate (edge buried inside the polygon, e.g. pinch vertex):
    # fall back to the left side
    return np.array([-d[1], d[0]])


def _tab_polygon(poly: Polygon, seg: tuple,
                 base_scale: float = 1.0) -> Polygon | None:
    """Trapezoid glue tab attached to the segment seg, growing outward
    from poly: 45 degree bevels, depth clamped for short edges. None if
    the edge is too short to carry a tab or the tab would reach back
    into its own facet (possible on concave or holed facet boundaries,
    where 'outward' at the edge midpoint is not outward everywhere).

    `base_scale` (0 < s <= 1) shrinks the attachment base symmetrically
    around the edge midpoint before the depth/inset math runs, so the
    bevels stay 45 degrees on the shortened edge.

    The tab body must also keep `TAB_CLEARANCE` from its OWN facet
    beyond a narrow band around the attachment edge: on winding facets
    (long slivers that fold back on themselves) the next pass of the
    strip can run right through the tab's reach with a near-zero-area
    graze - the cut line would slice the surface anyway.
    """
    p1 = np.asarray(seg[0], dtype=float)
    p2 = np.asarray(seg[1], dtype=float)
    length = float(np.linalg.norm(p2 - p1))
    if length < TAB_MIN_EDGE:
        return None
    if base_scale < 1.0:
        # pull both ends toward the midpoint, then work with the
        # shortened base from here on
        d0 = (p2 - p1) / length
        shrink = (1.0 - base_scale) * 0.5 * length
        p1 = p1 + d0 * shrink
        p2 = p2 - d0 * shrink
        length = float(np.linalg.norm(p2 - p1))
        if length < TAB_MIN_EDGE:
            return None
    d = (p2 - p1) / length
    out = _outward_dir(poly, p1, p2)
    depth = min(TAB_DEPTH, 0.35 * length)
    inset = min(depth, 0.45 * length)   # 45 degrees, clamped on short edges
    q1 = p1 + d * inset + out * depth
    q2 = p2 - d * inset + out * depth
    tab = Polygon([tuple(p1), tuple(p2), tuple(q2), tuple(q1)])
    if not tab.is_valid:
        return None
    # the tab may only touch the facet along the attachment edge
    if tab.intersection(poly).area > 1e-3 * max(tab.area, 1e-12):
        return None
    # kerf clearance against the own facet's other passes: a graze with
    # near-zero overlap area still means cutting into the surface
    band = LineString([tuple(p1), tuple(p2)]).buffer(_TAB_ATTACH_BAND)
    body = tab.difference(band)
    if not body.is_empty and body.distance(poly) < TAB_CLEARANCE:
        return None
    return tab


def _tab_fits(net: Net, tab: Polygon, fid: int, taken: list) -> bool:
    """True when `tab` (attached to facet `fid` of `net`) keeps the
    `TAB_CLEARANCE` kerf distance to every other already placed tab and
    to every foreign facet of the same net.

    `taken` holds (polygon, bounds) pairs of the net's placed tabs; the
    axis-aligned bounds make the many candidate probes cheap (the exact
    distance test only runs on bbox hits, and a bbox gap larger than
    the clearance already proves the euclidean distance).
    """
    tb = tab.bounds
    for other, ob in taken:
        if (ob[0] - tb[2] > TAB_CLEARANCE
                or tb[0] - ob[2] > TAB_CLEARANCE
                or ob[1] - tb[3] > TAB_CLEARANCE
                or tb[1] - ob[3] > TAB_CLEARANCE):
            continue
        if tab.distance(other) < TAB_CLEARANCE:
            return False
    for f, poly in net.polys.items():
        if f == fid:
            continue
        fb = poly.bounds
        if (fb[0] - tb[2] > TAB_CLEARANCE
                or tb[0] - fb[2] > TAB_CLEARANCE
                or fb[1] - tb[3] > TAB_CLEARANCE
                or tb[1] - fb[3] > TAB_CLEARANCE):
            continue
        if tab.distance(poly) < TAB_CLEARANCE:
            return False
    return True


def _tab_base(tab: Polygon) -> tuple:
    """Attachment base segment (p1, p2) of a tab trapezoid: the ring
    starts with it (see _tab_polygon), so the first ring edge IS the
    base - also for a shrunk base_scale candidate."""
    c = list(tab.exterior.coords)
    return tuple(c[0]), tuple(c[1])


def _tab_open_coords(tab: Polygon) -> list:
    """Tab outline WITHOUT the attachment base: the three outer sides
    as one open polyline (p2 -> tip -> p1). The laser must not cut the
    base - the tab stays attached to its net there and folds along
    it, so the export draws the base as a fold line instead."""
    return list(tab.exterior.coords)[1:]


# hair-thin facet threshold (mm): a facet whose mean ring width
# (2 * area / ring length) is below this is narrower than any laser
# kerf - its outline is uncuttable and is dropped from the cut layer
_SLIVER_WIDTH_MM = 0.2


def _cut_lines(net: Net) -> list:
    """Cut polylines of one net with every tab base and every fold
    edge removed.

    The facet rings contain the attachment edges AND the interior
    fold edges, but neither may be cut: a tab stays attached and
    folds along its base, and two neighbouring facets stay attached
    and fold along their shared edge. Each ring is therefore
    differenced by its tabs' base segments and by ALL of the net's
    fold edges (built once per net). A ring with tabs or folds on it
    splits into open pieces; a fully free ring (e.g. a lone facet)
    passes through unchanged (closed).

    Differencing by the fold edges also erases the cut slivers of
    degenerate hair-thin band facets whose whole outline consists of
    fold edges.

    Hair-thin slivers narrower than _SLIVER_WIDTH_MM get a second,
    LOCALISED rule: only the parts of their outline that HUG the rest
    of the net - fold edges, tab bases and the rings of regular
    neighbour facets - are dropped from the cut layer. A hair slit
    running parallel to a score mark or a neighbour edge is
    uncuttable and used to render as a spurious black line next to
    the fold marks. Everything ELSE of a sliver's outline is genuine
    net silhouette - e.g. the rim of a hole that degenerated into a
    hair-thin annulus band - and STAYS cut, so the sheet's outline
    remains closed (dropping it used to erase whole hole/silhouette
    boundaries from the cut layer)."""
    bases: dict[int, list] = {}
    for entry in net.tabs:
        bases.setdefault(entry[0], []).append(LineString(_tab_base(entry[1])))
    fold_covered = None
    if net.folds:
        fold_covered = unary_union(
            [LineString([p1, p2]).buffer(1e-6)
             for (p1, p2, _k) in net.folds
             if float(np.linalg.norm(np.asarray(p2, dtype=float)
                                     - np.asarray(p1, dtype=float))) > 0.0])
    # degenerate hair-thin facets (mean ring width below
    # _SLIVER_WIDTH_MM): far narrower than any laser kerf. Only their
    # outline parts HUGGING the rest of the net (fold edges, tab
    # bases, regular neighbour rings) are removed - those hair slits
    # are uncuttable and would render as spurious black lines next to
    # the score marks. A sliver's FREE outline (its share of the net
    # silhouette, e.g. a degenerated hole rim) stays cut so the
    # outline remains closed.
    sliver_ids = [fid for fid, poly in net.polys.items()
                  if poly.length > 0.0
                  and 2.0 * poly.area / poly.length < _SLIVER_WIDTH_MM]
    sliver_covered = None
    if sliver_ids:
        anchor_lines = [LineString([p1, p2])
                        for (p1, p2, _k) in net.folds
                        if float(np.linalg.norm(
                            np.asarray(p2, dtype=float)
                            - np.asarray(p1, dtype=float))) > 0.0]
        anchor_lines.extend(base for bs in bases.values() for base in bs)
        for fid, poly in net.polys.items():
            if fid in sliver_ids:
                continue
            anchor_lines.extend(LineString(ring) for ring in
                                [poly.exterior, *poly.interiors])
        if anchor_lines:
            near_zone = unary_union(
                [line.buffer(1e-6) for line in anchor_lines]).buffer(
                _SLIVER_WIDTH_MM)
            hug = []
            for fid in sliver_ids:
                poly = net.polys[fid]
                for ring in [poly.exterior, *poly.interiors]:
                    near = LineString(ring).intersection(near_zone)
                    parts = near.geoms if hasattr(near, "geoms") else [near]
                    hug.extend(p for p in parts if p.length > 0.0)
            if hug:
                sliver_covered = unary_union(
                    [p.buffer(1e-6) for p in hug])
    out = []
    for fid, poly in net.polys.items():
        mine = bases.get(fid)
        for ring in [poly.exterior, *poly.interiors]:
            line = LineString(ring)
            if mine:
                covered = unary_union([b.buffer(1e-6) for b in mine])
                line = line.difference(covered)
            if fold_covered is not None:
                line = line.difference(fold_covered)
            if sliver_covered is not None:
                line = line.difference(sliver_covered)
            parts = line.geoms if hasattr(line, "geoms") else [line]
            for part in parts:
                coords = list(part.coords)
                if len(coords) >= 2:
                    out.append(coords)
    return out


# box padding around on-tab digits (mm): the 0.5 mm tab margin alone
# already keeps the kerf away from the glyphs and a tab holds only
# ONE label, so neighbour spacing padding would waste tab room
TAB_NUMBER_PAD = 0.1

# readability floor for digits engraved ON a tab (mm): deliberately
# below the 1.5 mm edge-label floor - the digits travel with their tab
# and pair up one-to-one with the partner edge number, so a smaller
# glyph is still unambiguous, and the extra range rescues numbers on
# tabs that could never hold a 1.5 mm label (long edges get deep but
# narrow tabs through the 0.35 * length depth cap)
TAB_NUMBER_MIN_SIZE = 1.0

# last-resort inner margin for on-tab digits (mm): the digits are
# ENGRAVED, not cut, so they only need to stay clear of the kerf of
# the tab outline - 0.4 mm inner margin + the 0.1 mm box pad keeps
# the glyphs ~0.5 mm away from the cut path, comfortably wider than
# any realistic kerf, while rescuing numbers on tabs whose 45 degree
# bevels already ate most of a shrunk base
TAB_NUMBER_MARGIN = 0.4

# extra-tight inner margin for the FINAL on-tab pass (mm): for small
# skewed tabs even TAB_NUMBER_MARGIN leaves no room for the 1.0 mm
# floor font. The label box is deliberately generous (a 3-digit box
# is ~30 percent wider than the glyphs), so 0.25 mm still keeps the
# actual digits well clear of the tab's cut path
TAB_NUMBER_TIGHT_MARGIN = 0.25


def _place_number_on_tab(tab: Polygon, seg: tuple, number: int,
                         size: float) -> tuple | None:
    """Fit a glue pair number INSIDE its tab trapezoid.

    The number is engraved on the tab body (Pepakura style): the tab
    folds over to its partner edge, so the digits travel with the tab
    and the pairing reads directly off the sheet - a number floating
    next to a neighbouring edge can no longer be mistaken for the
    tab's own. Hard constraints: the label box stays fully inside the
    tab with a kerf-safe margin from the tab outline (digits must not
    be severed by the cut around the tab).

    Five passes, first fit wins: parallel to the base with the full
    label box (the sheet-wide convention), then with the tighter
    on-tab box, then rotated 90 deg (digits stacked across the tab),
    then the tight box again with the reduced TAB_NUMBER_MARGIN
    inner clearance for tabs whose 45 degree bevels ate the shrunk
    base, and finally the extra-tight TAB_NUMBER_TIGHT_MARGIN region
    with a finer candidate grid for small skewed tabs. On-tab digits
    may shrink to the 1.0 mm TAB_NUMBER_MIN_SIZE floor (edge labels
    keep 1.5 mm).

    Returns (position, angle, used_size) or None when even the
    smallest font has no room (very small tabs) - the caller then
    falls back to the classic edge number next to the base."""
    margin = 0.5  # mm: kerf + a breath of clearance around the digits
    inner = tab.buffer(-margin)
    if inner.is_empty or inner.area <= 0:
        return None
    tight = tab.buffer(-TAB_NUMBER_MARGIN)
    p1 = np.asarray(seg[0], dtype=float)
    p2 = np.asarray(seg[1], dtype=float)
    length = max(float(np.linalg.norm(p2 - p1)), 1e-9)
    d = (p2 - p1) / length
    # candidate rows from just inside the base towards the tip: the
    # trapezoid is widest at its base, so a number that misses the
    # centroid (small tab, tapered body) often still fits near the
    # base line; the centroid stays in the list as a last row
    ring = tab.exterior.coords
    base_mid = (np.asarray(ring[0], dtype=float)
                + np.asarray(ring[1], dtype=float)) / 2.0
    tip_mid = (np.asarray(ring[2], dtype=float)
               + np.asarray(ring[3], dtype=float)) / 2.0
    depth_vec = tip_mid - base_mid
    depth = max(float(np.linalg.norm(depth_vec)), 1e-9)
    n_dir = depth_vec / depth
    rows = [base_mid + n_dir * frac * depth
            for frac in (0.15, 0.3, 0.45, 0.6, 0.75, 0.9)]
    rows.append(np.asarray(inner.centroid.coords[0], dtype=float))

    # on-tab shrink steps: like _font_shrinks but clamped TO the
    # on-tab floor instead of dropped, and with a finer 0.4 step, so a
    # 2.5 mm label walks 2.5 -> 1.75 -> 1.25 -> 1.0 mm on a tight tab
    shrinks = tuple(dict.fromkeys(
        max(size * s, TAB_NUMBER_MIN_SIZE) / size
        for s in (1.0, 0.7, 0.5, 0.4)))

    def fits(angle: float, pad: float, region: Polygon,
             fine: bool = False) -> tuple | None:
        for shrink in shrinks:
            s = size * shrink
            # each row also slides along the base direction (long
            # tabs leave room off-centre); the grid stays fine enough
            # for the tight vertical fallback on small tabs. The last
            # pass walks a denser grid: on a small skewed tab the
            # feasible box region is a few tenths of a mm wide and a
            # coarse grid steps over it.
            step = (0.25 if fine else 0.5) * s
            n_steps = min(12 if fine else 6,
                          max(3, int(length / step)))
            grid_rows = (rows if not fine else
                         [base_mid + n_dir * frac * depth
                          for frac in np.arange(0.1, 0.95, 0.1)]
                         + [np.asarray(inner.centroid.coords[0],
                                       dtype=float)])
            candidates = list(grid_rows)
            for row in grid_rows:
                for k in range(1, n_steps + 1):
                    candidates.extend([row + d * k * step,
                                       row - d * k * step])
            for pos in candidates:
                box = Polygon(_label_box(pos, angle, number, s, pad))
                if region.contains(box):
                    return tuple(pos), angle, s
        return None

    tightest = tab.buffer(-TAB_NUMBER_TIGHT_MARGIN)
    for angle, pad, region, fine in (
            (_label_angle(seg), 0.5, inner, False),
            (_label_angle(seg), TAB_NUMBER_PAD, inner, False),
            (_label_angle(seg) + 90.0, TAB_NUMBER_PAD, inner, False),
            (_label_angle(seg), TAB_NUMBER_PAD, tight, False),
            (_label_angle(seg), TAB_NUMBER_PAD, tightest, True)):
        result = fits(angle, pad, region, fine)
        if result is not None:
            return result
    return None


# a tab may never point back into its own net: a tab whose body lies
# inside the net's outline (in an enclosed channel or hole of a
# doubled-back net) - or whose direction re-enters the net fill within
# this range - would be cut as an island inside the cut-out surface
# outline, which makes the net useless in practice even when the kerf
# clearance alone would allow it. Such a tab is rejected by the ladder
# (other side / shrunk base / drop; the blocked-pair net split then
# separates the geometry so the pair gets its room elsewhere)
_TAB_INWARD_RANGE = 8.0  # mm


def _net_footprint(net: Net) -> tuple:
    """(foot, filled, prep_foot, prep_filled) of a net: the exact
    union of its facet polygons and the same union with interior rings
    filled (exterior rings only), plus prepared wrappers for the many
    point probes of the inward-tab check. Callers cache the tuple per
    net - the union of a few hundred facets is far too expensive to
    rebuild per candidate tab.
    """
    foot = unary_union(list(net.polys.values()))
    parts = foot.geoms if foot.geom_type == "MultiPolygon" else [foot]
    filled = unary_union([Polygon(p.exterior) for p in parts])
    return (foot, filled, shapely.prepared.prep(foot),
            shapely.prepared.prep(filled))


def _tab_inward(tab: Polygon, seg: tuple, footprint: tuple) -> bool:
    """True when the tab points back into its own net.

    Two cases are rejected (the net's facet union is `footprint`):
    (a) the tab body (attachment band removed) lies INSIDE the net's
    visual outline - in an enclosed channel or hole of a doubled-back
    net, where both walls are the net's own surface; and (b) the tab's
    pointing direction (base midpoint -> body centroid) re-enters the
    net fill within `_TAB_INWARD_RANGE`, i.e. the tab aims at the
    net's own geometry across a narrow gap. Both make the tab an
    island inside the cut-out outline: the kerf clearance alone is
    not enough to call such a tab laserable.
    """
    foot, filled, prep_foot, prep_filled = footprint
    body = tab.difference(
        LineString([tuple(seg[0]), tuple(seg[1])])
        .buffer(_TAB_ATTACH_BAND))
    if body.is_empty:
        return False
    # (a) inside the outline: within a hole of the footprint
    c = body.representative_point()
    if prep_filled.contains(c) and not prep_foot.contains(c):
        return True
    # (b) pointing back at the net: sample along the base-midpoint ->
    # body-centroid direction, starting just outside the attachment
    # edge; the first sample inside the fill is a hit
    p1 = np.asarray(seg[0], dtype=float)
    p2 = np.asarray(seg[1], dtype=float)
    mid = (p1 + p2) / 2.0
    cc = np.asarray(body.centroid.coords[0])
    d = cc - mid
    n = float(np.linalg.norm(d))
    if n < 1e-9:
        return False
    d /= n
    t = 0.5
    while t < _TAB_INWARD_RANGE:
        if prep_foot.covers(Point(tuple(mid + d * t))):
            return True
        t += 0.25
    return False


# gap between a number's label box and its own cut line, tried in
# order when placing an edge number: the number sits INSIDE its own
# facet close to its edge (papercraft style). The gap is measured from
# the BOX edge, not the box centre, so every number keeps the same
# visible distance from its edge; later tiers only widen the gap when
# nothing fits closer, and the search slides along the edge within a
# tier before widening (see _place_label)
_LABEL_EDGE_GAPS = (0.8, 2.0, 3.5)

# uniform size for the classic edge numbers (partner edges of tabbed
# pairs, tabless pairs, outside fallbacks). Optimizing the size per
# edge made equal-length edges alternate between 2.5 and 1.75 mm
# depending on the local facet width behind them - deterministic, but
# it reads as random size jumping along a row of edges. One global
# size keeps every edge number looking the same; the ON-TAB numbers
# keep their own ladder (a bigger tab earns bigger digits).
EDGE_NUMBER_SIZE = 1.75

# clearance between an edge number's label box and any glue tab
# outline (mm): the tab gets CUT out along that outline, so digits
# touching it would be severed - keep a kerf-safe breathing gap
_LABEL_TAB_CLEARANCE = 0.2

# hard readability floor for engraved annotations (numbers, net name,
# orientation mark): below roughly 1.5 mm the digits stop being legible
# on lasered cardboard, so the font may shrink only down to this size
# (from the 2.5 mm base that allows the 0.7 step but not 0.5)
_MIN_LABEL_SIZE = 1.5


def _label_gap(size: float) -> float:
    """Minimum clearance between two number labels in mm.

    2.0 mm at the full 2.5 mm font, 1.5 mm at the readability floor,
    linear in between (so a shrunk label needs a bit less breathing
    room than a full-size one, but never less than the floor itself).
    """
    return 1.5 + 0.5 * (size - _MIN_LABEL_SIZE)


def _font_shrinks(size: float) -> tuple:
    """Font shrink steps that keep the result at or above the 1.5 mm
    readability floor (the step list is shared by numbers and tags)."""
    return tuple(s for s in (1.0, 0.7, 0.5) if size * s >= _MIN_LABEL_SIZE)


def _label_angle(seg: tuple) -> float:
    """Rotation for an edge number: parallel to the edge, normalized to
    [-90, 90) so the text never reads upside down."""
    p1 = np.asarray(seg[0], dtype=float)
    p2 = np.asarray(seg[1], dtype=float)
    d = p2 - p1
    length = float(np.linalg.norm(d))
    if length < 1e-9:
        return 0.0
    angle = float(np.degrees(np.arctan2(d[1] / length, d[0] / length)))
    if angle >= 90.0:
        angle -= 180.0
    elif angle < -90.0:
        angle += 180.0
    return angle


def _label_box(pos: np.ndarray, angle: float, number: int,
               size: float, pad: float = 0.5) -> np.ndarray:
    """Corner points of a rotated number label (an oriented bounding
    box): half length from a ~0.7*size digit width plus padding, half
    height from the cap height. The padding keeps neighbouring labels
    apart; on-tab numbers use a tighter box (TAB_NUMBER_PAD) because
    the tab margin already keeps the kerf away and the tab holds only
    ONE label."""
    half_len = 0.35 * size * len(str(number)) + pad
    half_w = 0.6 * size
    a = np.radians(angle)
    u = np.array([np.cos(a), np.sin(a)])
    v = np.array([-u[1], u[0]])
    # ring order (not a bowtie) so the box is a valid simple polygon
    return np.array([pos + s1 * half_len * u + s2 * half_w * v
                     for s1, s2 in ((-1.0, -1.0), (1.0, -1.0),
                                    (1.0, 1.0), (-1.0, 1.0))])


def _leader_start(pos, angle: float, number: int, size: float,
                  target, gap: float = 1.0) -> tuple | None:
    """Point where a leader line leaves its number's label box.

    The line runs from the box boundary (+ `gap`) toward `target` (the
    edge midpoint), so it never touches the digits - starting it at the
    number's centre made it run straight through the glyphs. Returns
    the (x, y) start point in the net frame, or None when the number
    already abuts the edge midpoint (box + gap reaches past it): the
    digits touch the edge anyway, so a leader would be pointless."""
    pos = np.asarray(pos, dtype=float)
    target = np.asarray(target, dtype=float)
    d = target - pos
    dist = float(np.linalg.norm(d))
    if dist < 1e-9:
        return tuple(pos)
    d /= dist
    a = np.radians(angle)
    u = np.array([np.cos(a), np.sin(a)])
    v = np.array([-u[1], u[0]])
    half_len = 0.35 * size * len(str(number)) + 0.5
    half_w = 0.6 * size
    du, dv = float(d @ u), float(d @ v)
    # distance from the centre to the box boundary along d ...
    t = float("inf")
    if abs(du) > 1e-12:
        t = min(t, half_len / abs(du))
    if abs(dv) > 1e-12:
        t = min(t, half_w / abs(dv))
    # ... plus the requested clearance
    t += gap
    if t >= dist:
        return None
    return tuple(pos + d * t)


def _boxes_overlap(a: np.ndarray, b: np.ndarray,
                   margin: float = 0.2) -> bool:
    """Exact overlap test for two convex rectangles (separating axis
    theorem on both boxes' edge normals).

    With the default small `margin` this is a plain overlap test with a
    tiny safety buffer. A larger `margin` turns it into a clearance
    test: the boxes then count as separated only when they are more
    than `margin` apart along SOME axis, which (because the projection
    separation along any axis lower-bounds the euclidean point
    distance) guarantees a euclidean clearance of at least `margin`
    between the two boxes.
    """
    for corners in (a, b):
        for i in range(len(corners)):
            edge = corners[(i + 1) % len(corners)] - corners[i]
            axis = np.array([-edge[1], edge[0]])
            norm = float(np.linalg.norm(axis))
            if norm < 1e-12:
                continue
            axis /= norm
            pa = a @ axis
            pb = b @ axis
            if pa.max() + margin < pb.min() or pb.max() + margin < pa.min():
                return False
    return True


def _label_free(pos: np.ndarray, angle: float, number: int, size: float,
                placed: list) -> bool:
    box = _label_box(pos, angle, number, size)
    if not placed:
        return True
    # minimum clearance to every already placed label (2.0 mm at the
    # full font, 1.5 mm at the floor - see _label_gap)
    gap = _label_gap(size)
    # cheap axis-aligned prefilter over all placed boxes at once (the
    # exact SAT test below then only sees the few surviving pairs; a
    # bbox separation of `gap` already proves the euclidean distance)
    P = np.asarray(placed)
    pb_min, pb_max = P.min(axis=1), P.max(axis=1)
    b_min, b_max = box.min(axis=0), box.max(axis=0)
    sep = ((pb_min > b_max + gap).any(axis=1)
           | (pb_max < b_min - gap).any(axis=1))
    return not any(_boxes_overlap(box, other, margin=gap)
                   for other in P[~sep])


def _place_label(poly: Polygon, seg: tuple, number: int, size: float,
                 placed: list, avoid: list | None = None,
                 blockers: list | None = None) -> tuple | None:
    """Greedy label placement for one edge number.

    Long edges are placed first (caller sorts). The label lives INSIDE
    its own facet, parallel to and near its edge, and must satisfy two
    hard constraints: its bounding box stays fully within the facet
    polygon (so it never crosses a cut or fold line) and it does not
    overlap an already placed annotation. Candidates are tried at
    increasing distance from the edge, then sliding along it in fixed
    steps. If the facet is too small the font shrinks in steps instead
    of giving up, but never below the 1.5 mm readability floor; only
    when even the smallest size has no inward room does the label move
    to the outside of the edge. There the box may cross lines of the
    net: when the caller passes `avoid` geometry (the net's fold lines
    plus its other facets), the fallback first tries spots clear of it
    - crossing a fold line would hide the fold direction, crossing a
    cut edge makes the number ambiguous - and only degrades to
    possibly-crossing spots when nothing clear fits (a slightly
    ambiguous number beats a lost one; the leader line reconnects it
    to its edge). The `blockers` geometry (the net's glue tab
    outlines, buffered) is stricter: it is honoured in the inside
    tier AND in the strict outside tier, because digits severed by
    the tab cut are worse than a lost or ambiguous number.

    Returns (position, angle, used_size, outside) with outside=True
    when the label landed outside its facet (the caller draws the
    leader line and reserves the box in the packing footprint), or
    None when NO clear spot exists at all - the caller then omits the
    number (an omitted number beats an overlapping one; the glue pair
    stays complete in the assembly guide)."""
    p1 = np.asarray(seg[0], dtype=float)
    p2 = np.asarray(seg[1], dtype=float)
    length = max(float(np.linalg.norm(p2 - p1)), 1e-9)
    d = (p2 - p1) / length
    out = _outward_dir(poly, p1, p2)
    mid = (p1 + p2) / 2.0
    angle = _label_angle(seg)
    inward = -out
    # size ladder: the caller's base size plus a last-resort step down
    # to the readability floor (kept so a uniform base size does not
    # turn tight spots into omissions)
    shrinks = tuple(dict.fromkeys(
        _font_shrinks(size)
        + (((_MIN_LABEL_SIZE / size),) if size > _MIN_LABEL_SIZE else ())))
    # prepared geometry makes the many containment probes cheap
    inside = shapely.prepared.prep(poly)
    # hard no-go zones (glue tab outlines): a number may never sit on
    # top of a tab - the tab gets cut out along that outline and the
    # digits would be severed, and even a merely touching label reads
    # as garbled at print size. Checked in the inside tier AND in the
    # strict outside tier.
    blockers = blockers or []

    def blocked(box: Polygon) -> bool:
        return any(box.intersects(g) for g in blockers)

    for shrink in shrinks:
        s = size * shrink
        slide = 0.8 * s
        n_steps = int(length / (2.0 * slide))

        def fits(pos: np.ndarray, s: float = s) -> bool:
            box = Polygon(_label_box(pos, angle, number, s))
            return (inside.contains(box)
                    and _label_free(pos, angle, number, s, placed)
                    and not blocked(box))

        half_w = 0.6 * s
        for edge_gap in _LABEL_EDGE_GAPS:
            # box EDGE (not centre) keeps the gap to the cut line, so
            # all numbers of one size sit at the same visible distance
            base = mid + inward * (edge_gap + half_w)
            if fits(base):
                return tuple(base), angle, s, False
            # slide along the edge (clamped to the edge extent) and retry
            for k in range(1, n_steps + 1):
                for shift in (k * slide, -k * slide):
                    pos = base + d * shift
                    if fits(pos):
                        return tuple(pos), angle, s, False
    # last resort: outside the facet (tiny/sliver facets). Containment
    # is impossible there, so containment cannot be a constraint any
    # more. With `avoid` geometry the strict tier first looks for spots
    # clear of fold lines and other facets; the permissive tier (or the
    # no-avoid call) accepts anything that keeps number-vs-number clear.
    for strict in ((True, False) if avoid else (False,)):
        for shrink in shrinks:
            s = size * shrink
            slide = 0.8 * s
            n_steps = int(length / (2.0 * slide))

            def free(pos, s=s, strict=strict) -> bool:
                if not _label_free(pos, angle, number, s, placed):
                    return False
                box = Polygon(_label_box(pos, angle, number, s))
                if blocked(box):
                    return False
                if not strict:
                    return True
                return not any(box.intersects(g) for g in avoid)

            half_w = 0.6 * s
            for edge_gap in _LABEL_EDGE_GAPS:
                base = mid + out * (edge_gap + half_w)
                if free(base):
                    return tuple(base), angle, s, True
                for k in range(1, n_steps + 1):
                    for shift in (k * slide, -k * slide):
                        pos = base + d * shift
                        if free(pos):
                            return tuple(pos), angle, s, True
    return None


def _place_net_tag(net: Net, net_labels_mode: str,
                   orient_marks_mode: str, placed: list) -> None:
    """Place one net's name/orientation tag against `placed` boxes.

    Shared by the unified annotator pass (which calls it BEFORE the
    edge numbers so numbers keep clear of the tag from the start) and
    by add_net_tags (which calls it for nets whose numbers already
    exist). Adaptive font size down to the readability floor; skipped
    gracefully when no facet offers a fitting spot."""
    name_text = net.name if net_labels_mode != "none" else ""
    side_msgid = "INSIDE" if orient_marks_mode == "inside" else "OUTSIDE"
    side_word = _(side_msgid) if orient_marks_mode != "none" else ""
    size = _STYLES["number"]["size"]
    for shrink in _font_shrinks(size):
        s = size * shrink
        spot = _find_tag_spot(net, s, name_text, side_word, placed)
        if spot is not None:
            break
    if spot is None:
        return
    net.tag = (spot[0], spot[1], s, name_text, side_msgid,
               net_labels_mode == "inside",
               orient_marks_mode == "inside")
    # keep any future placement passes clear of this block
    total_w, half_h, _ncx, _tcx, _wcx = _tag_metrics(
        name_text, side_word, s)
    cx, cy = spot
    hx, hy = total_w / 2.0, half_h
    placed.append(np.array([[cx - hx, cy - hy], [cx + hx, cy - hy],
                            [cx + hx, cy + hy], [cx - hx, cy + hy]]))


def add_tabs_and_numbers(nets: list[Net], facets: list[Facet],
                         cuts: list, vertices: np.ndarray,
                         net_labels_mode: str = "outside",
                         orient_marks_mode: str = "outside",
                         leader_lines: bool = True) -> list:
    """Attach glue tabs and Pepakura-style edge numbers to the nets.

    Idempotent: any annotation state of the nets (tabs, numbers,
    leaders, tag) is reset first, so the pass can run again after a
    net split. Returns the BLOCKED glue pairs as
    (number, ida, idb, vi, vj) tuples - cut pairs whose tab ladder
    failed on BOTH sides against geometry (too short edges are not
    blocked); unfold_mesh splits the pair's net at such a pair so the
    two sides land in different nets and the tab gets its room.

    Every cut edge connects two facet sides and forms one glue pair
    (Pepakura convention: same number = glue together). The trapezoid
    tab is attached to exactly ONE of the two sides (the one with the
    lower facet id - deterministic) and carries the pair number
    ENGRAVED ON ITS BODY, so the pairing reads directly off the sheet;
    the bare partner edge keeps the same number next to it. When the
    tab is too small for its digits the classic edge number is placed
    next to the base instead (both sides numbered). Short edges get
    numbers but no tab (nothing to glue on).

    Tabs never collide: each candidate tab must keep the TAB_CLEARANCE
    kerf distance to every other tab of its net, to the net's foreign
    facets, and to its own facet's other passes (winding slivers); a
    tab that points back into its own net (body inside the net's
    outline, or aiming at the net's own fill across a narrow gap) is
    rejected as well. On a violation the candidate walks a
    deterministic ladder - other side of the edge first, then a shrunk
    base (75 %, 50 %), then the tab is dropped (the edge keeps its
    number, so the glue pair stays complete in the assembly guide).

    This is the UNIFIED annotation pass: every net gets its name, then
    - if label/mark modes are on - its name/orientation tag, and only
    then the edge numbers, all against ONE shared collision registry
    (no annotation can overlap another, whatever places first wins).
    Numbers are placed greedily from the longest to the shortest edge:
    they sit inside their own facet, rotated parallel to their edge,
    and slide along it or move deeper into the facet when they
    collide. The font shrinks in steps but never below the 1.5 mm
    readability floor; when even the smallest font has no inward room
    the number moves OUTSIDE its facet and - with leader_lines - gets
    a thin engraved line back to its edge; when no clear outside spot
    exists either, the number is omitted (net.omitted_numbers) rather
    than printed illegibly overlapping something else.
    """
    # idempotency: reset every net's annotation state first - the pass
    # may run again after a net split (see unfold_mesh's blocked-pair
    # loop), and the appended lists must not accumulate stale entries
    for net in nets:
        net.tabs.clear()
        net.edge_numbers.clear()
        net.leaders.clear()
        net.omitted_numbers = 0
        net.tag = None
    # names first: they are always set (metadata, assembly guide) even
    # when both label modes are off
    for i, net in enumerate(nets):
        net.name = f"NET {i + 1:02d}"
    net_of = {fid: net for net in nets for fid in net.facets}
    size = _STYLES["number"]["size"]
    # Net is a mutable dataclass (unhashable), so key candidates by id
    candidates: dict[int, list] = {}
    # pairs whose number is engraved ON their tab: (net id, fid, number)
    # - the tab side then gets NO separate edge number (the digits sit
    # on the tab body, the bare partner edge keeps its own)
    on_tab: set = set()
    def seg_key(seg) -> tuple:
        """Hashable key of a 2D segment (coordinates rounded to 1 nm)."""
        return tuple(np.round(np.asarray(seg, dtype=float).ravel(), 6))

    # per-net registry of the placed tabs (polygon + bounds) for the
    # tab collision ladder below
    tab_taken: dict[int, list] = {}
    # per-net cached footprint (exact + outline-filled, prepared) for
    # the inward-tab rule below
    footprints: dict[int, tuple] = {}
    # cut pairs whose tab ladder failed against geometry on BOTH sides
    blocked_pairs: list = []
    for number, (ida, idb, vi, vj) in enumerate(cuts, start=1):
        edge_pts = vertices[[vi, vj]]
        segs = {}
        for fid in (ida, idb):
            net = net_of[fid]
            # the shared edge in THIS side's accumulated net frame (the
            # two sides may sit in different nets or far apart in the
            # same net - that is exactly what the numbers pair up)
            loc = facets[fid].local2d(edge_pts)
            seg = net.transform(fid, loc)
            seg_t = (tuple(seg[0]), tuple(seg[1]))
            segs[fid] = seg_t
            candidates.setdefault(id(net), []).append(
                (fid, seg_t, number))
        # the tab goes on one deterministic side (lower facet id); on
        # a collision it moves to the other side, then shrinks its
        # base, and is dropped only as a last resort (the numbered
        # edge still glues via its partner tab on the other net side)
        rejected = False
        for base_scale in _TAB_BASE_SCALES:
            placed_tab = False
            for fid in (min(ida, idb), max(ida, idb)):
                net = net_of[fid]
                tab = _tab_polygon(net.polys[fid], segs[fid], base_scale)
                if tab is None:
                    # too short edges legitimately go without a tab;
                    # a long edge whose tab polygon was rejected (own
                    # facet clearance, invalid shape) is a blockage
                    length = float(np.linalg.norm(
                        np.asarray(segs[fid][1], dtype=float)
                        - np.asarray(segs[fid][0], dtype=float)))
                    if length >= TAB_MIN_EDGE:
                        rejected = True
                    continue
                footprint = footprints.get(id(net))
                if footprint is None:
                    footprint = _net_footprint(net)
                    footprints[id(net)] = footprint
                if _tab_inward(tab, segs[fid], footprint):
                    rejected = True
                    continue
                taken = tab_taken.setdefault(id(net), [])
                if not _tab_fits(net, tab, fid, taken):
                    rejected = True
                    continue
                # the tab base folds exactly like the virtual fold of
                # this cut pair would (convex pair -> the tab folds up
                # with the partner facet, mountain; concave -> valley):
                # folding by the pair's dihedral lays the tab flat on
                # the partner facet's inner side
                pa, pb = facets[ida], facets[idb]
                kind = (_fold_kind(pa, pb)
                        if hasattr(pa, "normal") and hasattr(pb, "normal")
                        else None)
                # Pepakura style: engrave the pair number ON the tab so
                # the pairing reads directly off the sheet; fall back to
                # the classic edge number when the tab is too small
                tab_num = _place_number_on_tab(tab, segs[fid], number,
                                               size)
                if tab_num is not None:
                    tpos, tangle, tsize = tab_num
                    on_tab.add((id(net), fid, number, seg_key(segs[fid])))
                net.tabs.append((fid, tab, segs[fid], number, kind,
                                 tab_num))
                taken.append((tab, tab.bounds))
                placed_tab = True
                break
            if placed_tab:
                break
        if not placed_tab and rejected:
            # both sides blocked against geometry: a candidate for the
            # blocked-tab net split (short edges are not blocked)
            blocked_pairs.append((number, ida, idb, vi, vj))
    # unified placement pass per net: tag block first, then the numbers
    # greedily from the longest to the shortest edge - all sharing one
    # collision registry, so no two annotations can end up on top of
    # each other
    for net_id, cands in candidates.items():
        net = next(n for n in nets if id(n) == net_id)
        cands.sort(
            key=lambda c: -float(np.linalg.norm(
                np.asarray(c[1][1]) - np.asarray(c[1][0]))))
        placed: list = []
        leaders_todo: list = []
        # on-tab numbers need NO box in the collision registry: they sit
        # >= TAB_NUMBER_TIGHT_MARGIN inside their tab, and every edge
        # number is kept >= _LABEL_TAB_CLEARANCE away from the tab
        # outline by the hard tab blocker below - so digits and edge
        # numbers can never touch. Reserving the boxes anyway pushed
        # every neighbour label 1.5-2.0 mm away from each numbered tab
        # (the label-vs-label gap) and cost dozens of avoidable
        # omissions in dense sliver clusters.
        if net_labels_mode != "none" or orient_marks_mode != "none":
            _place_net_tag(net, net_labels_mode, orient_marks_mode, placed)
        # avoidance geometry for the outside-facet fallback: fold lines
        # plus the other facets of this net (in the net frame)
        fold_lines = [LineString([p1, p2]) for p1, p2, _k in net.folds]
        # glue tab outlines are HARD blockers for every edge number:
        # a label on top of a tab would be severed by the tab's cut.
        # Union + buffer once per net so the per-candidate probe stays
        # a single intersects call.
        tab_blocker = None
        if net.tabs:
            tab_blocker = unary_union(
                [entry[1] for entry in net.tabs]).buffer(
                _LABEL_TAB_CLEARANCE)
        for fid, seg_t, number in cands:
            if (net_id, fid, number, seg_key(seg_t)) in on_tab:
                # the number travels ON the tab - a second copy next to
                # the base edge would just recreate the old ambiguity.
                # Keyed by SEGMENT, not (net, fid, number): a self pair
                # (both sides on the same net) must still number its
                # partner edge
                continue
            avoid = fold_lines + [poly for f, poly in net.polys.items()
                                  if f != fid]
            blockers = [tab_blocker] if tab_blocker is not None else None
            result = _place_label(net.polys[fid], seg_t, number,
                                  EDGE_NUMBER_SIZE, placed, avoid, blockers)
            if result is None:
                # no clear spot anywhere: omit instead of printing an
                # illegible overlap (the glue pair stays in the guide)
                net.omitted_numbers += 1
                continue
            text_pos, angle, used, outside = result
            if outside and leader_lines:
                leaders_todo.append((text_pos, angle, number, used, seg_t))
            placed.append(_label_box(np.asarray(text_pos), angle,
                                     number, used))
            net.edge_numbers.append(
                (fid, seg_t, number, text_pos, angle, used))
        # leader lines are recorded LAST and aim at the point of their
        # own edge NEAREST the digits (the foot of the perpendicular),
        # not at the edge midpoint: a number that slid along the edge
        # then gets a short line pointing straight at the edge section
        # next to it instead of a long diagonal across the neighbours.
        # A number placed after an outside label knows boxes, not
        # lines, and could still land on the line's path - so every
        # candidate line is checked against the FULL registry and
        # skipped when it would run through any digits (a missing line
        # beats a line through a number; the glue pair stays complete
        # in the assembly guide)
        box_polys = [Polygon(b) for b in placed]
        for text_pos, angle, number, used, seg_t in leaders_todo:
            p1 = np.asarray(seg_t[0], dtype=float)
            p2 = np.asarray(seg_t[1], dtype=float)
            d = p2 - p1
            tproj = float(np.clip(
                float((np.asarray(text_pos, dtype=float) - p1) @ d)
                / max(float(d @ d), 1e-9), 0.0, 1.0))
            anchor = tuple(p1 + d * tproj)
            start = _leader_start(text_pos, angle, number, used, anchor)
            if start is None:
                continue
            seg = LineString([tuple(start), tuple(anchor)])
            if any(seg.intersects(b) for b in box_polys):
                continue
            net.leaders.append((start, tuple(anchor)))
    return blocked_pairs


# tag block layout (fractions of the tag font size, consistent with
# _label_box's 0.7*size per character):
_TAG_CHAR_W = 0.7       # text advance width per character
_TAG_GAP = 0.5          # gap between name / triangle / side word
_TAG_TRI_W = 1.2        # triangle base width
_TAG_TRI_H = 1.0        # triangle height (apex up, +y)
_TAG_PADS = (1.0, 2.0, 3.0, 5.0)   # inset candidate pads, in mm


def _tag_metrics(name_text: str, side_word: str,
                 size: float) -> tuple[float, float, float, float, float]:
    """Widths and centres of the tag block elements.

    The block is laid out left to right as [name] [triangle] [side word]
    and centred on its anchor. Returns (total_w, half_h, name_cx, tri_cx,
    word_cx) - the x offsets of the element centres relative to the tag
    anchor (half_h covers triangle and text height)."""
    name_w = _TAG_CHAR_W * size * len(name_text)
    tri_w = _TAG_TRI_W * size
    word_w = _TAG_CHAR_W * size * len(side_word)
    gap = _TAG_GAP * size
    if side_word:
        # [name] gap [triangle] gap [word]; with the name off the
        # triangle+word pair keeps one gap between them
        total_w = (name_w + gap + tri_w + gap + word_w if name_text
                   else tri_w + gap + word_w)
    else:
        total_w = name_w
    half_h = 0.75 * size
    name_cx = -total_w / 2.0 + name_w / 2.0 if name_text else 0.0
    tri_cx = 0.0
    word_cx = 0.0
    if side_word:
        if name_text:
            left = name_w + _TAG_GAP * size
        else:
            left = 0.0
        tri_cx = -total_w / 2.0 + left + tri_w / 2.0
        word_cx = tri_cx + tri_w / 2.0 + _TAG_GAP * size + word_w / 2.0
    return total_w, half_h, name_cx, tri_cx, word_cx


def _find_tag_spot(net: Net, size: float, name_text: str,
                   side_word: str, placed: list) -> tuple | None:
    """Find a spot for the tag block inside the net's largest facet.

    The tag must sit fully inside one facet (so it never crosses a cut
    or fold line - same hard constraint as the edge numbers) and must
    not overlap an already placed number box. Candidate points are
    probed at increasing inset distances from the facet boundary. The
    placed list holds the net's edge-number boxes so the tag keeps
    clear of them (and vice versa: callers append the tag box here so
    numbers also avoid the tag).

    Returns (x, y) of the tag centre, or None when nothing fits."""
    total_w, half_h, _ncx, _tcx, _wcx = _tag_metrics(
        name_text, side_word, size)
    # half extents of the axis-aligned probe box (tag is horizontal)
    hx, hy = total_w / 2.0, half_h

    def tag_box(cx: float, cy: float) -> np.ndarray:
        return np.array([[cx - hx, cy - hy], [cx + hx, cy - hy],
                         [cx + hx, cy + hy], [cx - hx, cy + hy]])

    fid = max(net.polys, key=lambda f: net.polys[f].area)
    poly = net.polys[fid]
    inside = shapely.prepared.prep(poly)
    for pad in _TAG_PADS:
        smaller = poly.buffer(-pad)
        if smaller.is_empty:
            continue
        p = smaller.representative_point()
        box = tag_box(p.x, p.y)
        if not inside.contains(Polygon(box)):
            continue
        if any(_boxes_overlap(box, other) for other in placed):
            continue
        return (p.x, p.y)
    return None


def add_net_tags(nets: list[Net], net_labels_mode: str,
                 orient_marks_mode: str) -> None:
    """Name the nets and place a label/orientation tag inside each net.

    net_labels_mode and orient_marks_mode select what is printed:
    "outside" prints it readable on the sheet (the outside of the
    folded model), "inside" MIRRORS it so it reads correctly when the
    folded model is viewed from the inside (the engraving lands on the
    inner faces - keeps the outside clean), "none" skips the element.

    Every net always gets its name ("NET 01", ...) for the metadata;
    the tag itself is only placed when at least one element is on, and
    gracefully skipped when no facet offers a fitting spot.

    The full pipeline calls this logic INSIDE the unified annotation
    pass (add_tabs_and_numbers) with the tag placed BEFORE the numbers;
    this standalone form exists for callers that only want tags - it
    reuses the exact same placement and honours already placed numbers
    (the tag has to move, not the many small labels)."""
    for i, net in enumerate(nets):
        net.name = f"NET {i + 1:02d}"
    if net_labels_mode == "none" and orient_marks_mode == "none":
        return
    for net in nets:
        placed = [_label_box(np.asarray(pos), angle, number, tsize)
                  for _fid, _seg, number, pos, angle, tsize
                  in net.edge_numbers]
        _place_net_tag(net, net_labels_mode, orient_marks_mode, placed)


# ---------------------------------------------------------------------------
# sheet export (plain SVG; nesting, tabs and labels come later)
# ---------------------------------------------------------------------------


def layout_nets(nets: list[Net], sheet_w: float, sheet_h: float,
                margin: float,
                ) -> list[list[tuple[Net, tuple[float, float, float]]]]:
    """Simple left-to-right shelf placement per sheet (debugging fallback
    for --unfold-no-nest). Returns sheets; each sheet is a list of
    (net, (dx, dy, rot)) - the shelf never rotates (rot is always 0)."""
    sheets: list[list[tuple[Net, tuple[float, float, float]]]] = [[]]
    x, y, row_h = margin, margin, 0.0
    for net in nets:
        # bounds include the glue tabs: they must stay on the sheet too
        b = net.bounds()
        w, h = b[2] - b[0], b[3] - b[1]
        if x + w + margin > sheet_w and x > margin:
            x = margin
            y += row_h + margin
            row_h = 0.0
        if y + h + margin > sheet_h and sheets[-1]:
            sheets.append([])
            x, y, row_h = margin, margin, 0.0
        sheets[-1].append((net, (x - b[0], y - b[1], 0.0)))
        x += w + margin
        row_h = max(row_h, h)
    return sheets


def _union_all(geoms: list) -> BaseGeometry:
    """Unary union with a robust retry for nearly-degenerate inputs.

    Scanned meshes can project facets whose slivers are thinner than
    GEOS's overlay precision; the cascaded union then aborts with
    "TopologyException: Ring edge missing". Snapping the overlay to a
    fine 1e-9 grid makes it robust, and a sub-nanometre shift is far
    below any laser kerf, so the retry is paid only when the plain
    union actually throws.
    """
    try:
        return unary_union(geoms)
    except shapely.errors.GEOSException:
        try:
            return shapely.union_all(geoms, grid_size=1e-9)
        except TypeError:
            # GEOS without overlay-precision support: a hair-thin
            # buffer makes the same union robust as well
            return unary_union([g.buffer(1e-9) for g in geoms])


def _fully_covers(result: BaseGeometry, geoms: list,
                  tol: float = 0.01) -> bool:
    """True if every input geometry is covered by ``result`` (within a
    hair-thin area tolerance for boundary-touch numerics)."""
    for g in geoms:
        try:
            if g.difference(result).area > tol:
                return False
        except shapely.errors.GEOSException:
            return False
    return True


def _coverage_union(geoms: list) -> BaseGeometry:
    """Union that is VALIDATED, not just computed.

    GEOS's cascaded unary_union can silently return a shrunken result
    for certain inputs (observed: two adjacent glue tabs sharing an
    edge next to a fan of facets lost ~19,000 mm^2 without raising).
    A shrunken union here would make net_outline() understate the
    packing footprint, so the packer reserves too little room and nets
    overlap or spill over the sheet edge. Every candidate union is
    therefore checked for full coverage of its inputs, and a repair
    ladder rebuilds it a more expensive but trustworthy way:
    grid-snapped overlay, then per-geometry incremental union, then
    (conservative last resort) the convex hull."""
    result = _union_all(geoms).buffer(0)
    if _fully_covers(result, geoms):
        return result
    try:
        result = shapely.union_all(geoms, grid_size=1e-9).buffer(0)
        if _fully_covers(result, geoms):
            return result
    except (TypeError, shapely.errors.GEOSException):
        pass
    acc = geoms[0]
    for g in geoms[1:]:
        acc = acc.union(g)
    acc = acc.buffer(0)
    if _fully_covers(acc, geoms):
        return acc
    # Conservative fallback: the hull always covers every input.
    return _union_all(geoms).convex_hull


def net_outline(net: Net) -> Polygon:
    """Packing footprint of one net: facets plus glue tabs plus any
    edge number that had to move OUTSIDE its facet (sliver facets with
    no inward room). Outside labels become part of the footprint so the
    packer reserves their room and they can never reach a neighbour
    net's geometry or labels; a thin connector keeps each label fused
    to its net instead of exploding the convex-hull fallback.

    The footprint never keeps holes: the packer treats hollow interiors
    as free packing space (by design, for hollow layering parts), and a
    net placed inside another net's hole would look like a layout bug
    and confuse the builder."""
    outline = _coverage_union(
        [*net.polys.values(), *(t[1] for t in net.tabs)]).buffer(0)
    extras = []
    for fid, seg, _number, pos, angle, tsize in net.edge_numbers:
        box = Polygon(_label_box(np.asarray(pos, dtype=float),
                                 angle, _number, tsize))
        if net.polys[fid].covers(box):
            continue
        mid = (np.asarray(seg[0], dtype=float)
               + np.asarray(seg[1], dtype=float)) / 2.0
        link = LineString([tuple(pos), tuple(mid)]).buffer(
            0.15, cap_style=2)
        extras.append(box)
        extras.append(link)
    if extras:
        outline = _coverage_union([outline, *extras]).buffer(0)
    if outline.geom_type == "MultiPolygon":
        # tabs can touch their facet only at a point, which unions
        # into disconnected pieces; grow slightly until they fuse
        # (the nesting footprint may be a hair conservative, which
        # only widens the cutting gap)
        for eps in (0.01, 0.1, 1.0):
            outline = outline.buffer(eps)
            if outline.geom_type != "MultiPolygon":
                break
        else:  # truly disjoint net: pack its (safe) convex hull
            outline = outline.convex_hull
    # Drop the interior rings: the packer deliberately fills hollow
    # interiors (the layering mode nests inner layers inside a hollow
    # part's outer ring). A net's footprint must not offer that free
    # space, or a whole other net gets packed into this net's hole and
    # the sheet reads as broken even though no material ever overlaps.
    if outline.geom_type == "Polygon":
        outline = Polygon(outline.exterior)
    else:
        outline = MultiPolygon(
            [Polygon(g.exterior) for g in outline.geoms])
    return outline


def layout_nets_nested(nets: list[Net], sheet_w: float, sheet_h: float,
                       margin: float, workers: int = 0,
                       ) -> list[list[tuple[Net, tuple[float, float, float]]]]:
    """Nest the nets with the real nesting engine onto several sheets.

    Each net's outline (see net_outline) is packed by
    slicer.nest/nest_parallel - the same 8-strategy packer the layering
    mode uses - so nets keep a real cutting gap (margin) and spill onto
    more sheets instead of being squeezed together. Nets may be
    rotated; the placement (dx, dy, rot) is applied to every net
    element at export time. The footprints carry no holes (see
    net_outline), so a net is never nested inside another net.

    Returns sheets; each sheet is a list of (net, (dx, dy, rot)).
    """
    wrappers = [slicer.Part(0, 0.0, net_outline(net), tag=f"N{i:03d}")
                for i, net in enumerate(nets)]
    if workers > 1:
        packed = slicer.nest_parallel(wrappers, sheet_w, sheet_h, margin,
                                      workers)
    else:
        packed = slicer.nest(wrappers, sheet_w, sheet_h, margin, rotate=True)
    sheets = []
    for sheet in packed:
        row = []
        for placed in sheet.parts:
            net = nets[int(placed.part.tag[1:])]
            row.append((net, (placed.x, placed.y, placed.rot)))
        sheets.append(row)
    return sheets


def _xform_rot(x: float, y: float, rot: float) -> tuple[float, float]:
    """Rotate a net-frame point CCW about the origin.

    Matches slicer.rotate_poly, so the net geometry lands exactly where
    the nesting placed its outline.
    """
    if not rot:
        return x, y
    a = math.radians(rot)
    ca, sa = math.cos(a), math.sin(a)
    return x * ca - y * sa, x * sa + y * ca


def _svg_pts(coords, dx: float, dy: float, sheet_h: float,
             rot: float = 0.0) -> str:
    # SVG's y axis points down: the mirror maps our y-up net frame (the
    # view from OUTSIDE the model) into the display, so what you see is
    # the outside of the finished piece.
    pts = []
    for x, y in coords:
        xr, yr = _xform_rot(x, y, rot)
        pts.append(f"{xr + dx:.3f},{sheet_h - (yr + dy):.3f}")
    return " ".join(pts)


def _svg_line(p1, p2, dx: float, dy: float, sheet_h: float,
              rot: float = 0.0) -> tuple:
    (x1, y1), (x2, y2) = _xform_rot(*p1, rot), _xform_rot(*p2, rot)
    return (x1 + dx, sheet_h - (y1 + dy),
            x2 + dx, sheet_h - (y2 + dy))


# default line styles; user-configurable options are a later step
_STYLES = {
    "cut":     dict(stroke="black", width=0.1, dash=None),
    "tab":     dict(stroke="#888888", width=0.1, dash=None),
    "mountain": dict(stroke="#cc0000", width=0.1, dash="3,1.2,1,1.2"),
    # the mountain dash is capped at 3 mm: short fold edges (tab bases,
    # small facets) are everywhere, and a 6 mm dash covered >= 83% of
    # every edge <= 7.2 mm - those lines read as near-solid, i.e. as
    # CUT lines, breaking the dashed-scores / solid-cuts convention
    "valley":  dict(stroke="#0066cc", width=0.1, dash="2,1.2"),
    "number":  dict(fill="#555555", size=2.5),
    # same grey as the numbers: both render on the UNFOLD_TEXT layer, so
    # colour-based laser software (LightBurn & co.) gets ONE engraving
    # layer instead of two
    "tag":     dict(fill="#555555"),
}


def _tag_svg(net: Net, dx: float, dy: float, rot: float,
             sheet_h: float) -> list[str]:
    """Render one net's name/orientation tag as SVG elements.

    The tag is horizontal in the net frame and centred on net.tag[:2].
    "inside" elements are mirrored around their own vertical axis
    (scale(-1 1) after the translation) so they read correctly once the
    net is folded and viewed from the inside of the model."""
    tx, ty, size, name_text, side_msgid = net.tag[:5]
    name_inside, mark_inside = net.tag[5], net.tag[6]
    side_word = _(side_msgid) if side_msgid else ""
    # (the block width only matters for placement, not for rendering)
    _tw, _hh, name_cx, tri_cx, word_cx = _tag_metrics(
        name_text, side_word, size)
    rot_t = -rot if rot else 0.0
    txr, tyr = _xform_rot(tx, ty, rot)
    cx = txr + dx
    cy = sheet_h - (tyr + dy)
    fill = _STYLES["tag"]["fill"]
    fs = f'font-size="{size:.2f}"'
    items = []
    if name_text:
        ncx = -name_cx if name_inside else name_cx
        nxr, nyr = _xform_rot(tx + ncx, ty, rot)
        x, y = nxr + dx, sheet_h - (nyr + dy)
        if name_inside:
            # mirror the glyphs around the text's own vertical axis
            items.append(
                f'<text transform="translate({x:.3f} {y:.3f}) '
                f'rotate({rot_t:.1f}) scale(-1 1)" {fs} '
                f'fill="{fill}" text-anchor="middle" '
                f'dominant-baseline="middle">{name_text}</text>')
        else:
            items.append(
                f'<text x="{x:.3f}" y="{y:.3f}" '
                f'transform="rotate({rot_t:.1f} {x:.3f} {y:.3f})" '
                f'{fs} fill="{fill}" text-anchor="middle" '
                f'dominant-baseline="middle">{name_text}</text>')
    if side_word:
        # triangle: apex up, centred on its element centre
        tcx = -tri_cx if mark_inside else tri_cx
        w = _TAG_TRI_W * size / 2.0
        h = _TAG_TRI_H * size / 2.0
        pts = [(tx + tcx, ty + h), (tx + tcx - w, ty - h),
               (tx + tcx + w, ty - h)]
        items.append(
            f'<polygon points="{_svg_pts(pts, dx, dy, sheet_h, rot)}" '
            f'fill="{fill}"/>')
        wcx = -word_cx if mark_inside else word_cx
        wxr, wyr = _xform_rot(tx + wcx, ty, rot)
        x, y = wxr + dx, sheet_h - (wyr + dy)
        if mark_inside:
            items.append(
                f'<text transform="translate({x:.3f} {y:.3f}) '
                f'rotate({rot_t:.1f}) scale(-1 1)" {fs} '
                f'fill="{fill}" text-anchor="middle" '
                f'dominant-baseline="middle">{side_word}</text>')
        else:
            items.append(
                f'<text x="{x:.3f}" y="{y:.3f}" '
                f'transform="rotate({rot_t:.1f} {x:.3f} {y:.3f})" '
                f'{fs} fill="{fill}" text-anchor="middle" '
                f'dominant-baseline="middle">{side_word}</text>')
    return items


def export_svg(path, sheet_nets, sheet_w: float, sheet_h: float) -> None:
    """Write one sheet as grouped SVG: cuts (black), tabs (grey),
    mountain folds (red dash-dot), valley folds (blue dashed) and the
    UNFOLD_TEXT marks (glue edge numbers, leader lines plus the net
    name/orientation tags).

    The groups are real SVG layers (inkscape:groupmode="layer") and
    carry the same UNFOLD_* names as the DXF layers, so laser software
    sees one identical layer vocabulary in both formats."""
    cuts, tabs, mtn, val, nums, tags = [], [], [], [], [], []
    for net, (dx, dy, rot) in sheet_nets:
        for coords in _cut_lines(net):
            # open pieces where tabs attach: the tab bases stay uncut
            cuts.append(
                f'<polyline points="{_svg_pts(coords, dx, dy, sheet_h, rot)}" '
                f'fill="none" stroke="{_STYLES["cut"]["stroke"]}" '
                f'stroke-width="{_STYLES["cut"]["width"]}"/>')
        for entry in net.tabs:
            tab, kind = entry[1], (entry[4] if len(entry) > 4 else None)
            # open outline (the three outer sides) - the base is the
            # fold line below, cutting it would detach the tab
            tabs.append(
                f'<polyline points="{_svg_pts(_tab_open_coords(tab), dx, dy, sheet_h, rot)}" '
                f'fill="none" stroke="{_STYLES["tab"]["stroke"]}" '
                f'stroke-width="{_STYLES["tab"]["width"]}"/>')
            if kind:
                st = _STYLES[kind]
                p1, p2 = _tab_base(tab)
                x1, y1, x2, y2 = _svg_line(p1, p2, dx, dy, sheet_h, rot)
                dash = (f' stroke-dasharray="{st["dash"]}"' if st["dash"]
                        else "")
                (mtn if kind == "mountain" else val).append(
                    f'<line x1="{x1:.3f}" y1="{y1:.3f}" x2="{x2:.3f}" '
                    f'y2="{y2:.3f}" stroke="{st["stroke"]}" '
                    f'stroke-width="{st["width"]}"{dash}/>')
        for (_p1, _p2, kind) in net.folds:
            st = _STYLES[kind]
            x1, y1, x2, y2 = _svg_line(_p1, _p2, dx, dy, sheet_h, rot)
            dash = (f' stroke-dasharray="{st["dash"]}"' if st["dash"]
                    else "")
            (mtn if kind == "mountain" else val).append(
                f'<line x1="{x1:.3f}" y1="{y1:.3f}" x2="{x2:.3f}" '
                f'y2="{y2:.3f}" stroke="{st["stroke"]}" '
                f'stroke-width="{st["width"]}"{dash}/>')
        for _fid, _seg, number, (tx, ty), angle, tsize in net.edge_numbers:
            # the number sits parallel to its edge; SVG's y axis points
            # down (the frame is mirrored), so the rotation is negated
            txr, tyr = _xform_rot(tx, ty, rot)
            x = txr + dx
            y = sheet_h - (tyr + dy)
            # avoid a cosmetically odd "-0.0" for unrotated labels
            rot_t = -(angle + rot) if (angle or rot) else 0.0
            nums.append(
                f'<text x="{x:.3f}" y="{y:.3f}" '
                f'transform="rotate({rot_t:.1f} {x:.3f} {y:.3f})" '
                f'font-size="{tsize:.2f}" '
                f'fill="{_STYLES["number"]["fill"]}" '
                f'text-anchor="middle" '
                f'dominant-baseline="middle">{number}</text>')
        # numbers engraved ON their tab (Pepakura style): the digits
        # travel with the tab, so the pairing reads directly off the
        # sheet - same grey and rotation convention as the edge numbers
        for entry in net.tabs:
            tab_num = entry[5] if len(entry) > 5 else None
            if tab_num is None:
                continue
            (tx, ty), angle, tsize = tab_num
            txr, tyr = _xform_rot(tx, ty, rot)
            x = txr + dx
            y = sheet_h - (tyr + dy)
            rot_t = -(angle + rot) if (angle or rot) else 0.0
            nums.append(
                f'<text x="{x:.3f}" y="{y:.3f}" '
                f'transform="rotate({rot_t:.1f} {x:.3f} {y:.3f})" '
                f'font-size="{tsize:.2f}" '
                f'fill="{_STYLES["number"]["fill"]}" '
                f'text-anchor="middle" '
                f'dominant-baseline="middle">{entry[3]}</text>')
        # leader lines: numbers printed outside their facet get a thin
        # engraved line back to their edge midpoint (drawn on the same
        # UNFOLD_TEXT layer, same grey as the numbers)
        for (fx, fy), (mx, my) in net.leaders:
            x1, y1, x2, y2 = _svg_line((fx, fy), (mx, my),
                                       dx, dy, sheet_h, rot)
            nums.append(
                f'<line x1="{x1:.3f}" y1="{y1:.3f}" x2="{x2:.3f}" '
                f'y2="{y2:.3f}" stroke="{_STYLES["number"]["fill"]}" '
                f'stroke-width="0.2"/>')
        if net.tag is not None:
            tags.extend(_tag_svg(net, dx, dy, rot, sheet_h))

    def group(gid: str, items: list) -> str:
        if not items:
            return ""
        # a real SVG layer (not just a group): Inkscape shows it as an
        # individual, hideable layer and the id matches the DXF layer name
        return (f'  <g id="{gid}" inkscape:groupmode="layer" '
                f'inkscape:label="{gid}">\n    '
                + "\n    ".join(items) + "\n  </g>\n")

    svg = (f'<?xml version="1.0" encoding="UTF-8"?>\n'
           f'<svg xmlns="http://www.w3.org/2000/svg" '
           f'xmlns:inkscape="http://www.inkscape.org/namespaces/inkscape" '
           f'width="{sheet_w}mm" height="{sheet_h}mm" '
           f'viewBox="0 0 {sheet_w} {sheet_h}">\n'
           f'  <g id="unfold">\n'
           + group("UNFOLD_CUT", cuts)
           + group("UNFOLD_TAB", tabs)
           + group("UNFOLD_FOLD_MTN", mtn)
           + group("UNFOLD_FOLD_VAL", val)
           + group("UNFOLD_TEXT", nums + tags)
           + '  </g>\n</svg>\n')
    path.write_text(svg, encoding="utf-8")


def _tag_dxf(msp, ezdxf, net: Net, dx: float, dy: float,
             rot: float) -> None:
    """Render one net's name/orientation tag as DXF entities.

    Mirrored ("inside") text uses the TEXT width factor -1.0 (DXF
    group code 41, exposed by ezdxf as dxf.width) - AutoCAD/ODA
    viewers render it mirrored; not every lightweight DXF viewer does
    (documented caveat in the README). The triangle is a closed
    LWPolyline whose vertices are pre-mirrored, so it needs no special
    entity attribute."""
    tx, ty, size, name_text, side_msgid = net.tag[:5]
    name_inside, mark_inside = net.tag[5], net.tag[6]
    side_word = _(side_msgid) if side_msgid else ""
    _tw, _hh, name_cx, tri_cx, word_cx = _tag_metrics(
        name_text, side_word, size)
    rotation = round(rot, 1)

    def put_text(text: str, cx_off: float, mirrored: bool) -> None:
        xr, yr = _xform_rot(tx + cx_off, ty, rot)
        attribs = {"layer": "UNFOLD_TEXT", "height": round(size, 3),
                   "rotation": rotation}
        text_entity = msp.add_text(text, dxfattribs=attribs)
        if mirrored:
            # negative TEXT width factor (group code 41) mirrors the
            # glyphs; ezdxf's protected setter clamps it to positive,
            # hence unprotected_set
            text_entity.dxf.unprotected_set("width", -1.0)
        text_entity.set_placement(
            (round(xr + dx, 3), round(yr + dy, 3)),
            align=ezdxf.enums.TextEntityAlignment.MIDDLE_CENTER)

    if name_text:
        put_text(name_text, -name_cx if name_inside else name_cx,
                 name_inside)
    if side_word:
        tcx = -tri_cx if mark_inside else tri_cx
        w = _TAG_TRI_W * size / 2.0
        h = _TAG_TRI_H * size / 2.0
        pts = []
        for ox, oy in ((0.0, h), (-w, -h), (w, -h)):
            xr, yr = _xform_rot(tx + tcx + ox, ty + oy, rot)
            pts.append((round(xr + dx, 3), round(yr + dy, 3)))
        msp.add_lwpolyline(pts, dxfattribs={"layer": "UNFOLD_TEXT",
                                            "closed": True})
        put_text(side_word, -word_cx if mark_inside else word_cx,
                 mark_inside)


def export_dxf(path, sheet_nets, sheet_w: float, sheet_h: float) -> None:
    """Write one sheet as DXF with unfold layers (y-up, mm).

    Layers: UNFOLD_CUT (black), UNFOLD_TAB (grey), UNFOLD_FOLD_MTN
    (red short dash-dot: a custom linetype matching the SVG dash
    pattern, since the built-in DASHDOT has a fixed inch-scale
    pattern), UNFOLD_FOLD_VAL (blue, DASHED) and UNFOLD_TEXT for the
    glue edge numbers, the leader lines, the net names and the
    orientation marks."""
    ezdxf = slicer._import_ezdxf()
    doc = ezdxf.new("R2010", setup=True)
    doc.units = ezdxf.units.MM
    msp = doc.modelspace()
    doc.layers.add("UNFOLD_CUT", color=slicer.hex_to_aci("#000000"))
    doc.layers.add("UNFOLD_TAB", color=slicer.hex_to_aci("#888888"))
    # same 3/1.2/1/1.2 mm rhythm as the SVG mountain style; the built-in
    # DASHDOT template is inch-scaled and would not match it
    doc.linetypes.add(
        "UNFOLD_MTN_DASHDOT", pattern=[3.0, -1.2, 0.0, -1.2],
        description="dash 3, gap 1.2, dot 1, gap 1.2 (mm)")
    doc.layers.add("UNFOLD_FOLD_MTN", color=slicer.hex_to_aci("#cc0000"),
                   linetype="UNFOLD_MTN_DASHDOT")
    doc.layers.add("UNFOLD_FOLD_VAL", color=slicer.hex_to_aci("#0066cc"),
                   linetype="DASHED")
    doc.layers.add("UNFOLD_TEXT", color=slicer.hex_to_aci("#555555"))

    def add_ring(ring, layer: str, dx: float, dy: float,
                 rot: float = 0.0, closed: bool = True) -> None:
        pts = []
        for x, y in ring.coords:
            xr, yr = _xform_rot(x, y, rot)
            pts.append((round(xr + dx, 3), round(yr + dy, 3)))
        msp.add_lwpolyline(pts, dxfattribs={"layer": layer,
                                            "closed": closed})

    for net, (dx, dy, rot) in sheet_nets:
        for coords in _cut_lines(net):
            # open pieces where tabs attach: the tab bases stay uncut
            add_ring(LineString(coords), "UNFOLD_CUT", dx, dy, rot,
                     closed=False)
        for entry in net.tabs:
            tab, kind = entry[1], (entry[4] if len(entry) > 4 else None)
            # open outline (the three outer sides) - the base is the
            # fold line below, cutting it would detach the tab
            add_ring(LineString(_tab_open_coords(tab)), "UNFOLD_TAB",
                     dx, dy, rot, closed=False)
            if kind:
                layer = ("UNFOLD_FOLD_MTN" if kind == "mountain"
                         else "UNFOLD_FOLD_VAL")
                p1, p2 = _tab_base(tab)
                (p1x, p1y), (p2x, p2y) = (_xform_rot(*p1, rot),
                                          _xform_rot(*p2, rot))
                msp.add_line((round(p1x + dx, 3), round(p1y + dy, 3)),
                             (round(p2x + dx, 3), round(p2y + dy, 3)),
                             dxfattribs={"layer": layer})
        for (p1, p2, kind) in net.folds:
            layer = ("UNFOLD_FOLD_MTN" if kind == "mountain"
                     else "UNFOLD_FOLD_VAL")
            (p1x, p1y), (p2x, p2y) = _xform_rot(*p1, rot), _xform_rot(*p2, rot)
            msp.add_line((round(p1x + dx, 3), round(p1y + dy, 3)),
                         (round(p2x + dx, 3), round(p2y + dy, 3)),
                         dxfattribs={"layer": layer})
        for _fid, _seg, number, (tx, ty), angle, tsize in net.edge_numbers:
            # DXF is y-up: the edge-parallel rotation plus the net's
            # nesting rotation go in directly
            txr, tyr = _xform_rot(tx, ty, rot)
            msp.add_text(
                str(number),
                dxfattribs={"layer": "UNFOLD_TEXT",
                            "height": round(tsize, 3),
                            "rotation": round(angle + rot, 1)},
            ).set_placement((round(txr + dx, 3), round(tyr + dy, 3)),
                            align=ezdxf.enums.TextEntityAlignment.MIDDLE_CENTER)
        # numbers engraved ON their tab (Pepakura style): same grey,
        # same rotation convention as the edge numbers
        for entry in net.tabs:
            tab_num = entry[5] if len(entry) > 5 else None
            if tab_num is None:
                continue
            (tx, ty), angle, tsize = tab_num
            txr, tyr = _xform_rot(tx, ty, rot)
            msp.add_text(
                str(entry[3]),
                dxfattribs={"layer": "UNFOLD_TEXT",
                            "height": round(tsize, 3),
                            "rotation": round(angle + rot, 1)},
            ).set_placement((round(txr + dx, 3), round(tyr + dy, 3)),
                            align=ezdxf.enums.TextEntityAlignment.MIDDLE_CENTER)
        # leader lines: same vocabulary as the SVG (thin engraved line
        # from an outside number back to its edge midpoint)
        for (fx, fy), (mx, my) in net.leaders:
            (fxr, fyr), (mxr, myr) = (_xform_rot(fx, fy, rot),
                                      _xform_rot(mx, my, rot))
            msp.add_line((round(fxr + dx, 3), round(fyr + dy, 3)),
                         (round(mxr + dx, 3), round(myr + dy, 3)),
                         dxfattribs={"layer": "UNFOLD_TEXT"})
        if net.tag is not None:
            _tag_dxf(msp, ezdxf, net, dx, dy, rot)
    doc.saveas(path)


def _esc(text: str) -> str:
    """Escape a string for use inside SVG text elements."""
    return (text.replace("&", "&amp;").replace("<", "&lt;")
            .replace(">", "&gt;"))


def export_guide(path, nets: list[Net], cuts: list) -> None:
    """Write the assembly guide sheet next to the nets.

    A plain printable SVG (not a laser sheet): a thumbnail of every
    net plus the list of glue pairs - which edge number joins which
    two nets (same number marks both sides of a glue edge, Pepakura
    convention). Everything comes from data the unfold already has:
    net outlines, net names and the cut-edge facet pairs.

    The page width is A4 (210 mm); the height grows with the number of
    nets and glue pairs so a browser or Inkscape can print it at 100 %
    scale over multiple pages if needed."""
    fid2net = {fid: net.name for net in nets for fid in net.facets}
    pairs = [(k, fid2net[ida], fid2net[idb])
             for k, (ida, idb, _vi, _vj) in enumerate(cuts, start=1)]

    margin = 12.0
    page_w = 210.0
    cell_w, cell_h, cell_gap = 44.0, 34.0, 4.0
    name_h = 5.0
    cols = max(1, int((page_w - 2 * margin + cell_gap)
                      // (cell_w + cell_gap)))
    grid_rows = -(-len(nets) // cols) if nets else 0
    pair_cols = 2 if len(pairs) > 40 else 1
    pair_row_h = 5.0
    header_h = 20.0
    height = (margin + header_h + grid_rows * (cell_h + cell_gap)
              + 10.0 + -(-len(pairs) // pair_cols) * pair_row_h + margin)

    svg = [f'<?xml version="1.0" encoding="UTF-8"?>\n'
           f'<svg xmlns="http://www.w3.org/2000/svg" '
           f'width="{page_w:g}mm" height="{height:g}mm" '
           f'viewBox="0 0 {page_w:g} {height:g}">\n']
    text = 'font-family="sans-serif" fill="#555555"'
    svg.append(f'  <text x="{margin}" y="{margin + 5}" font-size="7" '
               f'{text}>{_esc(_("Assembly guide"))}</text>\n')
    svg.append(f'  <text x="{margin}" y="{margin + 11}" font-size="3.5" '
               f'{text}>{_esc(_("Glue edge pairs - the number on a tab "
                                 "glues onto the edge with the same number "
                                 "(tabless pairs: the same number marks "
                                 "both edges)."))}</text>\n')

    # net thumbnails: outline scaled into its cell, y flipped (SVG is
    # y-down, the net frame is y-up)
    for i, net in enumerate(nets):
        row, col = divmod(i, cols)
        cx = margin + col * (cell_w + cell_gap)
        cy = margin + header_h + row * (cell_h + cell_gap)
        poly = net_outline(net)
        minx, miny, maxx, maxy = poly.bounds
        w = max(maxx - minx, 1e-9)
        h = max(maxy - miny, 1e-9)
        s = min((cell_w - 6.0) / w, (cell_h - name_h - 4.0) / h, 1.5)
        ox = cx + (cell_w - w * s) / 2.0
        oy = cy + (cell_h - name_h - h * s) / 2.0

        def pt(x: float, y: float) -> str:
            return f"{ox + (x - minx) * s:.2f},{oy + (maxy - y) * s:.2f}"

        for ring in [poly.exterior, *poly.interiors]:
            pts = " ".join(pt(x, y) for x, y in ring.coords)
            svg.append(f'  <polyline points="{pts}" fill="none" '
                       f'stroke="#000000" stroke-width="0.2"/>\n')
        svg.append(f'  <text x="{cx + cell_w / 2:.1f}" '
                   f'y="{cy + cell_h - 1.5:.1f}" font-size="3.5" '
                   f'text-anchor="middle" {text}>{_esc(net.name)}</text>\n')

    # glue pair list, two columns when it gets long
    y0 = margin + header_h + grid_rows * (cell_h + cell_gap) + 10.0
    col_w = (page_w - 2 * margin) / pair_cols
    for j, (k, a, b) in enumerate(pairs):
        row, col = divmod(j, pair_cols)
        svg.append(f'  <text x="{margin + col * col_w:.1f}" '
                   f'y="{y0 + row * pair_row_h:.1f}" font-size="3.2" '
                   f'{text}>{k} · {_esc(a)} ↔ {_esc(b)}</text>\n')
    svg.append('</svg>\n')
    path.write_text("".join(svg), encoding="utf-8")


# ---------------------------------------------------------------------------
# reconstruction metadata (--reconstruct reads this back)
# ---------------------------------------------------------------------------

META_NAME = "unfold-meta.json"


def _write_meta(path, mesh: trimesh.Trimesh, facets, nets, folds,
                face2facet) -> None:
    """Write the reconstruction metadata next to the sheets.

    The sheets (SVG/DXF) carry the flat nets; this file carries the
    assembly instructions: for every net the pose of its root facet in
    the original mesh frame, the surface triangulation of every facet
    in the facet's LOCAL 2D frame, and the fold graph - for every fold
    edge both sides' local 2D edge endpoints with an explicit
    correspondence (a_edge[k] glues onto b_edge[k]).

    reconstruct_run folds the nets back by walking that graph: each
    child frame is derived from the shared 3D edge and the facet's
    stored outward normal - the fold angles are instructions, exactly
    like a papercraft folding guide - and NOT a replay of the flatten
    placements, so reconstruction independently verifies the unfold.

    Meta version 2 also stores, per triangle, the ORIGINAL vertex
    indices: the fold-back maps each facet through its own (slightly
    bowed) plane, so copies of one physical vertex drift apart along
    the seams - up to ~2x the facet bow along cut edges, where no fold
    anchors them together. Knowing the original topology lets the
    reconstruction collapse all copies of a vertex onto their mean,
    which keeps the rebuilt mesh watertight for ANY bow magnitude.
    """
    faces_of: dict[int, list[int]] = {}
    for face, fid in enumerate(face2facet):
        faces_of.setdefault(int(fid), []).append(face)
    net_of = {fid: net for net in nets for fid in net.facets}

    nets_json = []
    for net in nets:
        root = facets[net.facets[0]]
        facets_json = []
        for fid in net.facets:
            f = facets[fid]
            tris = []
            for face in faces_of.get(fid, []):
                corners = f.local2d(mesh.vertices[mesh.faces[face]])
                tris.append([[float(x), float(y)] for x, y in corners])
            facets_json.append({
                "fid": int(fid),
                "normal": [float(c) for c in f.normal],
                "tris": tris,
                # original vertex indices per triangle corner (meta v2):
                # lets --reconstruct weld the drifted copies of one
                # physical vertex back together exactly
                "tris_idx": [[int(v) for v in mesh.faces[face]]
                             for face in faces_of.get(fid, [])],
            })
        folds_json = []
        for ida, idb, vi, vj in folds:
            if net_of[ida] is not net:
                continue
            verts = mesh.vertices[[vi, vj]]
            ea = facets[ida].local2d(verts)
            eb = facets[idb].local2d(verts)
            # the endpoint correspondence is the IDENTITY by
            # construction: ea[k] and eb[k] are both projections of the
            # same 3D vertex verts[k]. (The flatten may map the child's
            # edge with swapped ends IN THE NET - that is a net-frame
            # placement detail and says nothing about which 3D vertices
            # the edge endpoints are.)
            folds_json.append({
                "a": int(ida), "b": int(idb),
                "a_edge": [[float(x), float(y)] for x, y in ea],
                "b_edge": [[float(x), float(y)] for x, y in eb],
                # meta v3: the TRUE shared 3D edge (in vi, vj order - the
                # same order as a_edge/b_edge). Anchoring each child at
                # its true edge keeps the fold-back free of accumulated
                # drift: anchoring at the parent's mapped edge instead
                # compounds the facets' bow deviation along the tree
                # path (mm-scale on strongly bowed models, and the drift
                # field depends on the tree shape - extra overlap cuts
                # re-root the sub nets and changed it).
                "edge3d": [[float(c) for c in mesh.vertices[v]]
                           for v in (vi, vj)],
            })
        nets_json.append({
            "root": int(net.facets[0]),
            # net name + tag info (additive since meta v3; a GUI can
            # read them without bumping the meta version)
            "name": net.name,
            "tag": ({"x": round(net.tag[0], 3), "y": round(net.tag[1], 3),
                     "size": round(net.tag[2], 3),
                     "name": net.tag[3],
                     "side": net.tag[4] or None,
                     "name_inside": net.tag[5],
                     "mark_inside": net.tag[6]}
                    if net.tag is not None else None),
            "root_frame": {
                "normal": [float(c) for c in root.normal],
                "origin": [float(c) for c in root.origin],
                "u": [float(c) for c in root.u],
                "v": [float(c) for c in root.v],
            },
            "facets": facets_json,
            "folds": folds_json,
        })
    meta = {"mode": "unfold", "version": 3, "nets": nets_json}
    path.write_text(json.dumps(meta), encoding="utf-8")


def _frame_map(frame: tuple, pts) -> np.ndarray:
    """Map local 2D points through a 3D facet frame (o + x*u + y*v)."""
    o, u, v = frame
    pts = np.asarray(pts, dtype=float)
    return o + np.outer(pts[:, 0], u) + np.outer(pts[:, 1], v)


def _child_frame(parent_frame: tuple, parent_edge, child_edge,
                 child_normal: np.ndarray) -> tuple:
    """Derive the 3D frame of a facet folded around a shared edge.

    The 3D edge comes from the parent's already-folded frame; the
    child's plane is fixed by its outward normal; the in-plane rotation
    follows from aligning the child's local edge components (a, b)
    with the 3D edge: solving a*u + b*(n x u) = w yields
    u = (a*w - b*(n x w)) / |w|^2 (n is perpendicular to the edge).
    """
    e = _frame_map(parent_frame, parent_edge)
    w = e[1] - e[0]
    length2 = float(w @ w)
    if length2 < 1e-18:
        raise SystemExit(_("reconstruct: degenerate fold edge"))
    c = np.asarray(child_edge, dtype=float)
    a = float(c[1, 0] - c[0, 0])
    b = float(c[1, 1] - c[0, 1])
    if abs(np.sqrt(a * a + b * b) - np.sqrt(length2)) \
            > 1e-6 * max(1.0, np.sqrt(length2)):
        raise SystemExit(
            _("reconstruct: fold edge length differs between the sides"))
    n = np.asarray(child_normal, dtype=float)
    u = (a * w - b * np.cross(n, w)) / length2
    # merged facets can bow slightly off their fitted plane, so the
    # stored normal is not exactly perpendicular to every edge of the
    # facet (bow ~1e-3 mm) and the solved u picks up a tiny error.
    # Gram-Schmidt against n and renormalize: the induced distortion
    # stays orders of magnitude below the export rounding, while the
    # frame is exactly orthonormal again.
    u = u - n * float(u @ n)
    norm_u = float(np.linalg.norm(u))
    if norm_u < 1e-12:
        raise SystemExit(_("reconstruct: child frame is degenerate"))
    u = u / norm_u
    v = np.cross(n, u)
    origin = e[0] - (c[0, 0] * u + c[0, 1] * v)
    # the reconstructed frame must be a proper orthonormal basis
    if abs(float(np.dot(u, v))) > 1e-9 or \
            abs(float(np.dot(u, u) - 1.0)) > 1e-9:
        raise SystemExit(
            _("reconstruct: child frame is not orthonormal"))
    return origin, u, v


def _anchored_child_frame(child_edge, edge3d: np.ndarray,
                          child_normal: np.ndarray) -> tuple:
    """Pose a facet exactly on its fitted plane at its TRUE 3D edge.

    Unlike _child_frame (which anchors the child at the parent's
    mapped edge and thereby compounds bow drift along the fold path),
    this anchors the child directly at the true shared edge stored in
    meta v3: the pose is path independent, so cutting extra fold edges
    (overlap resolution) cannot change the reconstruction.

    The true edge does not lie exactly in the child's fitted plane
    (merged facets bow off it), so the frame maps the child's local
    edge onto the edge's projection onto that plane; the residual
    off-plane component stays local to the facet and never grows.
    """
    c = np.asarray(child_edge, dtype=float)
    e3 = np.asarray(edge3d, dtype=float)
    n = np.asarray(child_normal, dtype=float)
    n = n / float(np.linalg.norm(n))
    d3 = e3[1] - e3[0]
    w = d3 - n * float(d3 @ n)          # edge projected into the plane
    length2 = float(w @ w)
    if length2 < 1e-18:
        raise SystemExit(_("reconstruct: degenerate fold edge"))
    d_local = c[1] - c[0]
    # the local edge length matches the in-plane edge length; compare
    # against the projection (the true edge carries the facet's bow)
    if abs(float(np.linalg.norm(d_local)) - np.sqrt(length2)) \
            > 1e-4 * max(1.0, np.sqrt(length2)):
        raise SystemExit(
            _("reconstruct: fold edge length differs between the sides"))
    what = w / np.sqrt(length2)
    # solve a*u + b*(n x u) = w_hat for the local edge direction
    # (a, b) = d_local / |d_local|: u = a*w_hat - b*(n x w_hat)
    a = float(d_local[0])
    b = float(d_local[1])
    llen = float(a * a + b * b)
    u = (a * what - b * np.cross(n, what)) / llen
    u = u - n * float(u @ n)
    norm_u = float(np.linalg.norm(u))
    if norm_u < 1e-12:
        raise SystemExit(_("reconstruct: child frame is degenerate"))
    u = u / norm_u
    v = np.cross(n, u)
    origin = e3[0] - (c[0, 0] * u + c[0, 1] * v)
    return origin, u, v


# vertices of the same mesh corner arriving via different fold paths
# differ only by float noise, but the 3-decimal rounding below can
# push them to opposite sides of a rounding boundary (0.001 mm apart)
# - 0.002 mm safely catches those splits while being orders of
# magnitude below any real geometric detail (mm-scale models)
_WELD_EPS = 0.002


def _weld_vertices(verts: np.ndarray, faces: np.ndarray,
                   eps: float = _WELD_EPS) -> tuple:
    """Merge vertices closer than eps mm into their cluster mean.

    The exact np.unique dedup before this pass cannot join vertices
    that the rounding split apart, which leaves hairline cracks along
    the fold seams (observed: 442 open edges in 3 boundary loops on
    the low-poly bunny). Union-find over KD-tree neighbour pairs
    clusters the split copies; the cluster mean is snapped back onto
    the 3-decimal export grid and re-deduplicated exactly, so the
    exported mesh stays on its canonical coordinate grid.
    """
    from scipy.spatial import cKDTree

    n = len(verts)
    if n < 2:
        return verts, faces
    parent = list(range(n))

    def find(i: int) -> int:
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    for a, b in cKDTree(verts).query_pairs(eps):
        ra, rb = find(a), find(b)
        if ra != rb:
            parent[ra] = rb
    roots = np.array([find(i) for i in range(n)])
    if np.array_equal(roots, np.arange(n)):
        return verts, faces          # nothing to weld
    order, first = np.unique(roots, return_index=True)
    # cluster mean as representative (exact float, re-gridded below)
    means = np.array([verts[roots == r].mean(axis=0) for r in order])
    remap = np.full(n, -1, dtype=np.int64)
    remap[order] = np.arange(len(order))
    faces = remap[roots][faces.reshape(-1)].reshape(-1, 3)
    # snap the means onto the export grid and dedup exactly (two
    # cluster means can round onto the same grid point)
    means = np.round(means, 3)
    means, inv = np.unique(means, axis=0, return_inverse=True)
    faces = inv[faces.reshape(-1)].reshape(-1, 3)
    keep = ((faces[:, 0] != faces[:, 1]) & (faces[:, 1] != faces[:, 2])
            & (faces[:, 0] != faces[:, 2]))
    return means, faces[keep]


def _dedup_faces(faces: np.ndarray) -> np.ndarray:
    """Keep the first copy of every face (same 3 vertex indices).

    Residual self-overlap of a strongly curved net puts the same
    surface patch twice into the reconstruction; both copies weld onto
    the same original vertices (meta v2 indices), so identical index
    triples mark them as duplicates. The first copy keeps the
    fold-back orientation; later copies - often with flipped winding,
    which viewers render as black "holes" - are dropped."""
    if len(faces) == 0:
        return faces
    _u, first = np.unique(np.sort(faces, axis=1), axis=0,
                          return_index=True)
    return faces[np.sort(first)]


def _consistent_winding(faces: np.ndarray) -> np.ndarray:
    """Make the face orientation consistent over shared (2-face) edges.

    Breadth-first propagation from one seed per connected component: a
    neighbour reached across an edge is flipped when it traverses that
    edge in the SAME direction as the face it was reached from (after
    that face's own accumulated flip). Only exactly-2-face edges
    propagate; boundary and non-manifold edges are left alone.

    Returns the face array with flipped faces reversed in place."""
    n = len(faces)
    if n == 0:
        return faces
    edge_faces: dict[tuple[int, int], list[int]] = {}
    flist = faces.tolist()
    for fi, (a, b, c) in enumerate(flist):
        for u, v in ((a, b), (b, c), (c, a)):
            edge_faces.setdefault((min(u, v), max(u, v)), []).append(fi)
    flip = np.zeros(n, dtype=bool)
    visited = np.zeros(n, dtype=bool)
    for seed in range(n):
        if visited[seed]:
            continue
        visited[seed] = True
        stack = [seed]
        while stack:
            fi = stack.pop()
            f = flist[fi]
            directed = [(f[0], f[1]), (f[1], f[2]), (f[2], f[0])]
            if flip[fi]:
                directed = [(v, u) for u, v in directed]
            for u, v in directed:
                lst = edge_faces.get((min(u, v), max(u, v)), [])
                if len(lst) != 2:
                    continue
                other = lst[0] if lst[1] == fi else lst[1]
                if visited[other] or other == fi:
                    continue
                # the neighbour must traverse the shared edge opposite
                # to this face's effective direction
                g = flist[other]
                flip[other] = (u, v) in ((g[0], g[1]), (g[1], g[2]),
                                         (g[2], g[0]))
                visited[other] = True
                stack.append(other)
    if not flip.any():
        return faces
    out = np.array(faces, dtype=faces.dtype, copy=True)
    out[flip] = out[flip][:, ::-1]
    return out


def reconstruct_run(args, model_out, meta_path) -> None:
    """Rebuild the 3D model from unfolded sheets (called from
    slicer.main when --reconstruct finds unfold-meta.json).

    The nets are folded back by walking the fold graph: the root facet
    keeps its stored pose, every child frame is derived from the shared
    3D edge and the facet's stored outward normal (the fold angle is an
    instruction, not a replay of the flatten placements). All triangles
    are then mapped through their facet frames and exported as one
    surface mesh - which should coincide with the original up to float
    noise, which is exactly what tests/check_unfold.py verifies.

    Meta v2 stores the original vertex index of every triangle corner:
    the fold-back maps each facet through its own (slightly bowed)
    plane, so the copies of one physical vertex drift apart along the
    seams (up to ~2x the facet bow across cut edges). Collapsing all
    copies of a vertex onto their mean rebuilds the exact original
    topology for any bow magnitude; metas without the indices fall
    back to a small-tolerance proximity weld.
    """
    import trimesh

    _setup_lang(args.lang)
    data = json.loads(meta_path.read_text(encoding="utf-8"))
    triangles: list[np.ndarray] = []
    tri_ids: list = []       # original vertex indices per corner (v2)
    n_facets = 0
    for net in data["nets"]:
        root = net["root"]
        rf = net["root_frame"]
        frames = {root: (np.array(rf["origin"]), np.array(rf["u"]),
                         np.array(rf["v"]))}
        folds = net["folds"]
        pending = deque(folds)
        while pending:
            fold = pending.popleft()
            a, b = fold["a"], fold["b"]
            if a in frames and b in frames:
                continue
            if a not in frames and b not in frames:
                pending.append(fold)      # parent not folded yet
                continue
            if a in frames:
                parent, child = a, b
                p_edge, c_edge = fold["a_edge"], fold["b_edge"]
            else:
                parent, child = b, a
                p_edge, c_edge = fold["b_edge"], fold["a_edge"]
            c_normal = np.array(next(f["normal"] for f in net["facets"]
                                     if f["fid"] == child))
            if "edge3d" in fold:
                # meta v3: anchor the child at its TRUE shared 3D edge
                # instead of the parent's mapped edge - bow deviations
                # then stay local to each facet instead of compounding
                # along the fold path (path-independent poses)
                frames[child] = _anchored_child_frame(
                    c_edge, np.asarray(fold["edge3d"]), c_normal)
            else:
                frames[child] = _child_frame(frames[parent], p_edge,
                                             c_edge, c_normal)
        for facet in net["facets"]:
            frame = frames[facet["fid"]]
            ids = facet.get("tris_idx")
            for k, tri in enumerate(facet["tris"]):
                triangles.append(_frame_map(frame, tri))
                tri_ids.append(None if ids is None else ids[k])
        n_facets += len(net["facets"])

    if not triangles:
        raise SystemExit(
            _("reconstruct: no triangles in the unfold metadata"))
    # round like the sheet export: full float64 coordinates survive an
    # STL round trip badly (float32 quantisation)
    pts = np.round(np.vstack(triangles), 3)
    if all(t is not None for t in tri_ids):
        # structural weld (meta v2): all copies of one original vertex
        # are one physical point - average them, then dedup exactly
        ids = np.concatenate([np.asarray(t, dtype=np.int64)
                              for t in tri_ids])
        order = np.unique(ids)
        remap = np.searchsorted(order, ids)
        sums = np.zeros((len(order), 3))
        np.add.at(sums, remap, pts)
        counts = np.bincount(remap, minlength=len(order))
        verts = np.round(sums / counts[:, None], 3)
        uverts, inv = np.unique(verts, axis=0, return_inverse=True)
        faces = inv[remap].reshape(-1, 3)
    else:
        # legacy meta (v1): dedup exactly, then proximity-weld the
        # rounding-split copies
        # Deduplicate vertices ourselves instead of handing the rounded
        # soup to trimesh's process()/validate(): rounding collapses
        # nearly-degenerate sliver triangles, and trimesh's repair pass
        # then flips the winding of large numbers of neighbouring faces
        # (observed: 43% inverted on teardrop-hollow --unfold-no-merge,
        # volume off by 5x). np.unique with return_inverse gives a compact
        # vertex table plus per-corner indices, so every face keeps its
        # vertex order - and therefore its orientation - exactly as
        # computed by the fold-back.
        uverts, idx = np.unique(pts, axis=0, return_inverse=True)
        idx = idx.reshape(-1)
        faces = idx.reshape(-1, 3)
    # drop triangles that collapsed onto an edge or point through
    # rounding (an edge collapse: removing the zero-area faces it
    # creates keeps the surface closed)
    good = ((faces[:, 0] != faces[:, 1]) & (faces[:, 1] != faces[:, 2])
            & (faces[:, 0] != faces[:, 2]))
    faces = faces[good]
    if not all(t is not None for t in tri_ids):
        uverts, faces = _weld_vertices(uverts, faces)
    # the unfold may contain the same surface twice where a strongly
    # curved net still overlaps itself after the extra-cut resolution:
    # both copies weld onto the same original vertices (meta v2), so
    # they show up as duplicate faces - often with flipped winding,
    # which viewers render as black "holes". Keep the first copy of
    # each face, then propagate one consistent winding (local flips
    # only, no trimesh repair pass)
    n_before = len(faces)
    faces = _dedup_faces(faces)
    n_dups = n_before - len(faces)
    faces = _consistent_winding(faces)
    mesh = trimesh.Trimesh(vertices=uverts, faces=faces,
                           process=False)
    mesh.remove_unreferenced_vertices()
    if n_dups:
        print(_("Dropped {n} duplicate triangle(s) left by the nets' "
                "residual self-overlap.").format(n=n_dups))

    ext = model_out.suffix.lower()
    if ext not in (".stl", ".obj", ".ply"):
        raise SystemExit(
            _("Unsupported model format '{ext}' - use stl, obj or ply.")
            .format(ext=ext))
    model_out.parent.mkdir(parents=True, exist_ok=True)
    mesh.export(model_out)
    print(_("Reconstructed {n} facet(s) from {m} net(s) "
            "({t} triangles, watertight: {w}).").format(
                n=n_facets, m=len(data["nets"]), t=len(mesh.faces),
                w=bool(mesh.is_watertight)))
    print(_("Model: {x:.1f} x {y:.1f} x {z:.1f} mm written to {out}")
          .format(x=mesh.extents[0], y=mesh.extents[1], z=mesh.extents[2],
                  out=model_out))


def run(args) -> None:
    """--unfold entry point (dispatched from slicer.main)."""
    _setup_lang(args.lang)
    mesh = slicer.load_mesh(str(args.input), args.scale, args.height)
    facets, nets, folds, cuts, face2facet, (n_extra, n_splits) = unfold_mesh(
        mesh, merge=not args.unfold_no_merge,
        max_overlap=args.unfold_max_overlap / 100.0,
        max_overlap_mm=args.unfold_max_overlap_mm,
        net_labels_mode=args.unfold_net_labels,
        orient_marks_mode=args.unfold_orient_marks,
        leader_lines=not args.unfold_no_leader_lines)

    def edge_length(_a, _b, vi, vj) -> float:
        return float(np.linalg.norm(mesh.vertices[vi] - mesh.vertices[vj]))

    fold_len = sum(edge_length(*c) for c in folds)
    cut_len = sum(edge_length(*c) for c in cuts)
    n_mtn = sum(1 for net in nets for fold in net.folds
                if fold[2] == "mountain")
    n_val = sum(1 for net in nets for fold in net.folds
                if fold[2] == "valley")
    n_tabs = sum(len(net.tabs) for net in nets)
    print(_("Unfolded {inp}: {f} facets, {n} net(s)").format(
        inp=args.input, f=len(facets), n=len(nets)))
    if n_extra:
        net_area = sum(sum(p.area for p in net.polys.values())
                       for net in nets)
        total_overlap = sum(net.overlap for net in nets)
        print(_("Overlap: {n} extra cut(s) to keep the nets flat "
                "(self-overlap {pct:.1f} % of the net area).").format(
                    n=n_extra,
                    pct=100.0 * total_overlap / max(net_area, 1e-9)))
    if n_splits > 0:
        print(_("Blocked tabs: {n} net split(s) so blocked glue pairs "
                "got their tab room.").format(n=n_splits))
    print(_("Fold length {fl:.1f} mm ({m} mountain / {v} valley), "
            "cut length {cl:.1f} mm, {t} glue tab(s), {c} numbered "
            "glue edge(s)").format(fl=fold_len, m=n_mtn, v=n_val,
                                    cl=cut_len, t=n_tabs, c=len(cuts)))
    net_area = sum(sum(p.area for p in n.polys.values()) for n in nets)
    total_overlap = sum(n.overlap for n in nets)
    if total_overlap > 1e-6 * max(net_area, 1.0):
        print(_("WARNING: the nets overlap themselves by {o:.1f} mm^2 - "
                "unfoldings of strongly curved surfaces can "
                "self-intersect.").format(o=total_overlap), file=sys.stderr)

    args.output_dir.mkdir(parents=True, exist_ok=True)
    if args.unfold_no_nest:
        # legacy shelf placement (--unfold-no-nest): debugging aid and
        # escape hatch for degenerate single nets
        sheets = layout_nets(nets, args.sheet_width, args.sheet_height,
                             args.margin)
    else:
        workers = args.workers or max(1, (os.cpu_count() or 2) - 2)
        sheets = layout_nets_nested(nets, args.sheet_width,
                                    args.sheet_height, args.margin, workers)
    formats = args.format if isinstance(args.format, list) else [args.format]
    n_files = 0
    for k, sheet_nets in enumerate(sheets, start=1):
        for fmt in formats:
            out = args.output_dir / f"unfold-{k:02d}.{fmt}"
            if fmt == "svg":
                export_svg(out, sheet_nets, args.sheet_width,
                           args.sheet_height)
            else:
                export_dxf(out, sheet_nets, args.sheet_width,
                           args.sheet_height)
            n_files += 1
            print(_("Sheet {k}: {n} net(s) -> {out}").format(
                k=k, n=len(sheet_nets), out=out))
    # assembly guide: a printable overview sheet next to the laser
    # sheets - net thumbnails plus the glue pair list (cheap, and the
    # sheet numbers alone don't tell you where a net belongs or which
    # pairs to work through)
    export_guide(args.output_dir / "unfold-guide.svg", nets, cuts)
    print(_("Assembly guide written to {out}").format(
        out=args.output_dir / "unfold-guide.svg"))
    # reconstruction metadata: lets --reconstruct fold the nets back
    # into the 3D model without the original mesh
    _write_meta(args.output_dir / META_NAME, mesh, facets, nets, folds,
                face2facet)
    # count written files, not layouts: every layout is exported once
    # per format (svg + dxf = two files per sheet)
    print(_("Done: {s} sheet(s) x {f} format(s) = {n} file(s) in {d}/")
          .format(s=len(sheets), f=len(formats), n=n_files,
                  d=args.output_dir))
