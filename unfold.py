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

import sys
from collections import deque
from dataclasses import dataclass, field

import numpy as np
import trimesh
from shapely.affinity import affine_transform as _affine
from shapely.geometry import Polygon
from shapely.ops import unary_union

import slicer  # shared infrastructure; late import keeps CLI startup lean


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
    polys = [p if p.is_valid else p.buffer(0) for p in polys]
    polys = [p for p in polys if not p.is_empty]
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
    return unary_union(parts)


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
            raise SystemExit(
                f"facet {fid}: boundary loops could not be polygonized")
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
    folds: list = field(default_factory=list)   # ((x1, y1), (x2, y2))
    placement: dict[int, tuple] = field(default_factory=dict)  # fid -> (R, t)
    overlap: float = 0.0        # self-overlap area accumulated while placing

    def transform(self, fid: int, pts) -> np.ndarray:
        """Map local 2D points of facet fid into the net frame."""
        rot, trans = self.placement[fid]
        pts = np.asarray(pts, dtype=float)
        return pts @ rot.T + trans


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
    # float noise - but guard it anyway so drift cannot hide.
    if abs(len_src - len_dst) > 1e-6 * max(1.0, len_src):
        raise SystemExit(
            f"fold edge length mismatch: {len_src:.6f} vs {len_dst:.6f}")
    d_src = d_src / len_src
    d_dst = d_dst / len_dst
    cos = float(d_src @ d_dst)
    sin = float(d_src[0] * d_dst[1] - d_src[1] * d_dst[0])
    rot = np.array([[cos, -sin], [sin, cos]])
    trans = np.asarray(dst_a, float) - rot @ np.asarray(src_a, float)
    return rot, trans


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
            # it onto the same segment by construction
            seg = net.transform(other_fid, cl)
            net.folds.append((tuple(seg[0]), tuple(seg[1])))
            queue.append(other_fid)
    return net


def unfold_mesh(mesh: trimesh.Trimesh, merge: bool = True):
    """Full pipeline: facets -> spanning tree -> nets.

    Returns (facets, nets, folds, cuts, face2facet).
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
    return facets, nets, folds, cuts, face2facet


# ---------------------------------------------------------------------------
# sheet export (plain SVG; nesting, tabs and labels come later)
# ---------------------------------------------------------------------------


def layout_nets(nets: list[Net], sheet_w: float, sheet_h: float,
                margin: float) -> list[list[tuple[Net, tuple[float, float]]]]:
    """Simple left-to-right shelf placement per sheet (real nesting is a
    later step). Returns sheets; each sheet is a list of (net, offset)."""
    sheets: list[list[tuple[Net, tuple[float, float]]]] = [[]]
    x, y, row_h = margin, margin, 0.0
    for net in nets:
        bounds = np.array([p.bounds for p in net.polys.values()])
        w = float(bounds[:, 2].max() - bounds[:, 0].min())
        h = float(bounds[:, 3].max() - bounds[:, 1].min())
        if x + w + margin > sheet_w and x > margin:
            x = margin
            y += row_h + margin
            row_h = 0.0
        if y + h + margin > sheet_h and sheets[-1]:
            sheets.append([])
            x, y, row_h = margin, margin, 0.0
        sheets[-1].append((net, (x - float(bounds[:, 0].min()),
                                 y - float(bounds[:, 1].min()))))
        x += w + margin
        row_h = max(row_h, h)
    return sheets


def _svg_pts(coords, dx: float, dy: float, sheet_h: float) -> str:
    # SVG's y axis points down: mirror y like the stacked-mode exporter.
    return " ".join(f"{x + dx:.3f},{sheet_h - (y + dy):.3f}"
                    for x, y in coords)


def export_svg(path, sheet_nets, sheet_w: float, sheet_h: float) -> None:
    """Write one sheet: facet outlines solid, fold lines dashed red."""
    parts_svg = []
    for net, (dx, dy) in sheet_nets:
        for poly in net.polys.values():
            for ring in [poly.exterior, *poly.interiors]:
                parts_svg.append(
                    f'    <polyline points="{_svg_pts(ring.coords, dx, dy, sheet_h)}" '
                    f'fill="none" stroke="black" stroke-width="0.1"/>')
        for (p1, p2) in net.folds:
            parts_svg.append(
                f'    <line x1="{p1[0] + dx:.3f}" y1="{sheet_h - (p1[1] + dy):.3f}" '
                f'x2="{p2[0] + dx:.3f}" y2="{sheet_h - (p2[1] + dy):.3f}" '
                f'stroke="red" stroke-width="0.1" stroke-dasharray="1.5,1"/>')
    body = "\n".join(parts_svg)
    svg = (f'<?xml version="1.0" encoding="UTF-8"?>\n'
           f'<svg xmlns="http://www.w3.org/2000/svg" '
           f'width="{sheet_w}mm" height="{sheet_h}mm" '
           f'viewBox="0 0 {sheet_w} {sheet_h}">\n'
           f'  <g id="unfold">\n{body}\n  </g>\n</svg>\n')
    path.write_text(svg, encoding="utf-8")


def run(args) -> None:
    """--unfold entry point (dispatched from slicer.main)."""
    mesh = slicer.load_mesh(str(args.input), args.scale, args.height)
    facets, nets, folds, cuts, _face2facet = unfold_mesh(
        mesh, merge=not args.unfold_no_merge)

    def edge_length(_a, _b, vi, vj) -> float:
        return float(np.linalg.norm(mesh.vertices[vi] - mesh.vertices[vj]))

    fold_len = sum(edge_length(*c) for c in folds)
    cut_len = sum(edge_length(*c) for c in cuts)
    print(f"Unfolded {args.input}: {len(facets)} facets, {len(nets)} net(s)")
    print(f"Fold length {fold_len:.1f} mm, cut length {cut_len:.1f} mm")
    net_area = sum(sum(p.area for p in n.polys.values()) for n in nets)
    total_overlap = sum(n.overlap for n in nets)
    if total_overlap > 1e-6 * max(net_area, 1.0):
        print(f"WARNING: the nets overlap themselves by {total_overlap:.1f} "
              f"mm^2 - unfoldings of strongly curved surfaces can "
              f"self-intersect.", file=sys.stderr)

    args.output_dir.mkdir(parents=True, exist_ok=True)
    sheets = layout_nets(nets, args.sheet_width, args.sheet_height,
                         args.margin)
    for k, sheet_nets in enumerate(sheets, start=1):
        out = args.output_dir / f"unfold-{k:02d}.svg"
        export_svg(out, sheet_nets, args.sheet_width, args.sheet_height)
        print(f"Sheet {k}: {len(sheet_nets)} net(s) -> {out}")
    print(f"Done: {len(sheets)} sheet(s) in {args.output_dir}/")
