#!/usr/bin/env python3
"""Lasercut stacking slicer.

Slices a 3D model (STL, OBJ, PLY) into horizontal layers and exports the cut
contours per cardboard sheet as DXF and/or SVG.

Example:
    python3 slicer.py model.stl --thickness 2 --format dxf svg --output-dir out
    (--format defaults to svg; add dxf or both explicitly when needed)
"""

from __future__ import annotations

import argparse
import gettext
import json
import math
import multiprocessing
import os
import re
import subprocess
import sys
import time
from collections import Counter
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np
import shapely
import trimesh
from shapely.geometry import LineString, Point, Polygon, box
from shapely.geometry.polygon import orient
from shapely import make_valid

__version__ = "1.9.0"
from shapely.affinity import affine_transform, rotate, translate
from shapely.ops import polylabel, unary_union
from shapely.strtree import STRtree

MM = 1.0
DOMAIN = "cardboard_slicer"
LOCALE_DIR = Path(__file__).resolve().parent / "locale"


def _identity(text: str) -> str:
    return text


_ = _identity


def setup_i18n(lang: str | None = None) -> None:
    """Install the gettext translator for user-facing messages.

    With lang=None or "auto" the language is taken from the environment
    (LANGUAGE/LC_ALL/LANG). Unknown languages fall back to English.
    """
    global _
    if lang in (None, "auto"):
        translator = gettext.translation(DOMAIN, LOCALE_DIR, fallback=True)
    else:
        translator = gettext.translation(
            DOMAIN, LOCALE_DIR, languages=[lang], fallback=True)
    _ = translator.gettext
    # argparse carries its own hardcoded strings ("usage: ", "options", ...).
    # Route them through the same catalog so --help and error messages are
    # fully translated.
    argparse._ = _
    argparse.ngettext = translator.ngettext


@dataclass
class Part:
    layer: int
    z: float
    polygon: Polygon
    # Label planned BEFORE nesting, in model coordinates: (text, fs, x, y).
    # Exports rotate it with the nesting rotation and translate it with the
    # placement, so it always stays inside its part.
    label: tuple | None = None
    # True for the top layer in --top-label underside mode: the part is cut
    # mirrored so the label lands on the underside (marked with " u").
    mirrored: bool = False
    # Identification tag in the sheet file names (interlock mode: plate
    # tags like "A01"; None in stacked mode - the layer number is used).
    tag: str | None = None
    # Interlock reconstruction metadata (None in stacked mode): the plate's
    # family name and its plane offset. Exported as per-part metadata so
    # --reconstruct can place the plate back into 3D without the mesh.
    cs_family: str | None = None
    cs_offset: float | None = None


@dataclass
class Placed:
    part: Part
    x: float
    y: float
    rot: float = 0.0  # nesting rotation (degrees) applied to part.polygon


@dataclass
class Sheet:
    index: int
    parts: list = field(default_factory=list)


def load_mesh(path: Path, scale: float | None, target_height: float | None) -> trimesh.Trimesh:
    """Load an STL/OBJ/PLY mesh and optionally scale it."""
    mesh = trimesh.load(path, force="mesh")
    if not isinstance(mesh, trimesh.Trimesh):
        raise SystemExit(_("Could not load mesh geometry from {}.").format(path))
    if mesh.is_watertight is False:
        print(
            _("WARNING: mesh is not watertight – cut contours may be incomplete."),
            file=sys.stderr,
        )
    extents = mesh.extents
    print(
        _("Model loaded: {n} triangles, dimensions {x:.2f} x {y:.2f} x {z:.2f} mm").format(
            n=len(mesh.faces), x=extents[0], y=extents[1], z=extents[2])
    )
    if scale is not None and target_height is not None:
        raise SystemExit(_("--scale and --height cannot be combined."))
    if target_height is not None:
        if extents[2] <= 0:
            raise SystemExit(_("Model has no extent along Z – cannot scale to a target height."))
        scale = float(target_height) / extents[2]
        print(_("Scaling to target height {h} mm (factor {f:.4f})").format(
            h=target_height, f=scale))
    if scale is not None and scale != 1.0:
        mesh.apply_scale(scale)
        print(_("Scaled by factor {f}").format(f=scale))
    return mesh


def slice_layers(mesh: trimesh.Trimesh, thickness: float) -> list[Part]:
    """Cut the mesh into horizontal layers at the mid-plane of each sheet.

    Part.z is the layer height above the model base (bottom = 0), so labels
    are meaningful even when the model is not positioned at z = 0.
    """
    z_min, z_max = float(mesh.bounds[0][2]), float(mesh.bounds[1][2])
    count = max(1, math.ceil((z_max - z_min) / thickness - 1e-9))
    parts: list[Part] = []
    for i in range(count):
        z_mid = z_min + (i + 0.5) * thickness
        z_mid = min(z_mid, z_max - 1e-6)
        section = mesh.section(plane_origin=[0, 0, z_mid], plane_normal=[0, 0, 1])
        if section is None:
            continue
        try:
            _res = section.to_2D()
            planar, to_3d = _res[0], _res[1]
        except AttributeError:
            _res = section.to_planar()
            planar, to_3d = _res[0], _res[1]
        try:
            closed = planar.polygons_full
        except ModuleNotFoundError as exc:
            # trimesh raises this manually, so exc.name may be unset – fall
            # back to parsing the message ("No module named 'xyz'").
            m = re.search(r"No module named '([^']+)'", str(exc))
            mod = m.group(1) if m else (getattr(exc, "name", None) or "rtree")
            raise SystemExit(
                _("trimesh needs the missing module '{mod}' for polygon handling – "
                  "install it with: pip install {mod}").format(mod=mod))
        # Map the polygons back into the model's xy frame: to_2D() returns
        # every section in its own local frame whose origin jumps between
        # layers (e.g. when the section topology changes). Without this
        # step the relative layer positions are corrupted, which breaks
        # dowel hole alignment across layers and the --reconstruct stack.
        a, b = float(to_3d[0, 0]), float(to_3d[0, 1])
        c, d = float(to_3d[1, 0]), float(to_3d[1, 1])
        tx, ty = float(to_3d[0, 3]), float(to_3d[1, 3])
        for polygon in closed:
            if (a, b, c, d) != (1.0, 0.0, 0.0, 1.0):
                polygon = affine_transform(polygon, (a, b, c, d, 0.0, 0.0))
            polygon = translate(polygon, xoff=tx, yoff=ty)
            parts.append(Part(layer=i + 1, z=z_mid - z_min,
                              polygon=orient(polygon, 1.0)))
        if not planar.polygons_full:
            print(_("  Layer {n}: empty (skipped)").format(n=i + 1), file=sys.stderr)
    print(_("{layers} layers, {parts} contour parts cut.").format(
        layers=count, parts=len(parts)))
    return parts


def bbox(poly: Polygon) -> tuple[float, float]:
    minx, miny, maxx, maxy = poly.bounds
    return maxx - minx, maxy - miny


ROTATION_STEPS = (0, 15, 30, 45, 60, 75, 90)


def rotate_poly(poly: Polygon, deg: float) -> Polygon:
    """Rotate a polygon counter-clockwise by deg degrees around the origin."""
    if deg == 0:
        return poly
    a = math.radians(deg)
    ca, sa = math.cos(a), math.sin(a)

    def rp(p):
        return (p[0] * ca - p[1] * sa, p[0] * sa + p[1] * ca)

    return orient(Polygon([rp(p) for p in poly.exterior.coords],
                          [[rp(p) for p in r.coords] for r in poly.interiors]), 1.0)


def _part_key(p: Part):
    """Unique identity of a part for nesting caches and phase-2 bookkeeping.

    Interlock plates split into several components that all share the same
    (layer, z) - the plane number and z=0 - so the unique tag (A05, A05b,
    ...) is used when present. Stacked-mode parts (one part per layer,
    tag may be None) fall back to (layer, z), which is unique there.
    """
    return p.tag if p.tag is not None else (p.layer, p.z)


def nest(parts: list[Part], sheet_w: float, sheet_h: float, margin: float,
         rotate: bool = True, sort_mode: str = "area",
         phase2_rounds: int = 8, consolidate_from: float = 0.5) -> list[Sheet]:
    """Shelf packing plus a relocation pass that fills gaps and hollow parts.

    Phase 1 packs parts into shelves (largest first, several rotation
    angles, first shelf with room on any sheet). Phase 2 then moves parts
    from later sheets into free space on earlier sheets using exact
    bottom-left-fill with contour-level clearance: anchors are derived from
    the bounding-box corners of already placed parts including their
    interior rings, so smaller parts fill notches and can be nested inside
    the hollow interior of ring-shaped parts. Empty sheets are dropped; if
    a part fits nowhere, the program aborts with a clear message.

    sort_mode picks the phase 1 part ordering ("area", "max_dim",
    "tallest", "perimeter"); phase2_rounds and consolidate_from control
    the relocation sweeps. These knobs exist so the parallel multi-start
    run can try different strategies and keep the best result.
    """
    usable_w = sheet_w - 2 * margin
    usable_h = sheet_h - 2 * margin

    entries = []
    for part in parts:
        cands = []
        for deg in (ROTATION_STEPS if rotate else (0,)):
            poly = rotate_poly(part.polygon, deg)
            w, h = bbox(poly)
            cands.append((poly, w, h, deg))
        cands.sort(key=lambda c: (round(c[1] * c[2], 6), c[2]))
        fits_usable = [c for c in cands if c[1] <= usable_w and c[2] <= usable_h]
        if not fits_usable:
            w, h = bbox(part.polygon)
            entries.append((part, cands, None, w, h))
            continue
        best = fits_usable[0]
        entries.append((part, cands, best, best[1], best[2]))
    if sort_mode == "max_dim":
        entries.sort(key=lambda e: (-max(e[3], e[4]), -(e[3] * e[4])))
    elif sort_mode == "tallest":
        entries.sort(key=lambda e: (-e[4], -(e[3] * e[4])))
    elif sort_mode == "perimeter":
        entries.sort(key=lambda e: (-(e[3] + e[4]), -(e[3] * e[4])))
    else:
        entries.sort(key=lambda e: (-(e[3] * e[4]), -max(e[3], e[4])))

    sheets: list[Sheet] = []
    shelves: list[dict] = []  # {idx, sheet, y, h, cursor_x} in creation order
    placed_by_sheet: dict[int, list] = {}   # sheet index -> [(poly, x0, y0, x1, y1)]
    anchors_by_sheet: dict[int, list] = {}  # sheet index -> sorted [(ax, ay, mode, hw, hh)]
    free_area: dict[int, float] = {}        # sheet index -> rough free area
    blf_fail_cache: dict[int, set] = {}     # sheet index -> failed tries
    sheet_version: dict[int, int] = {}      # bumped on every placement change
    trees: dict[int, tuple] = {}            # sheet index -> (version, STRtree, polys)
    fail_ver: dict = {}                     # (part key, sheet) -> version at last
                                            # full no-fit scan
    # exact collision radius for shapely.dwithin: GEOS dwithin is
    # "distance <= r", so r one ulp below the threshold makes
    # dwithin(g1, g2, r) a drop-in replacement for the much slower
    # "g1.distance(g2) < margin - 1e-9" (verified equivalent on random
    # near-contact pairs; measured ~100x faster at 5 mm clearance)
    dwithin_r = math.nextafter(margin - 1e-9, -math.inf)
    thresh = margin - 1e-9          # bbox pre-filter radius (inclusive of
                                    # the boundary window dwithin_r..thresh:
                                    # there distance >= bbox-gap can still
                                    # fall below thresh, so the pre-filter
                                    # must keep those pairs)

    def new_sheet() -> int:
        sheet = Sheet(index=len(sheets) + 1)
        sheets.append(sheet)
        idx = len(sheets) - 1
        placed_by_sheet[idx] = []
        anchors_by_sheet[idx] = [(margin, sheet_h - margin, 0, 0, 0)]
        free_area[idx] = usable_w * usable_h
        blf_fail_cache[idx] = set()
        sheet_version[idx] = 0
        return idx

    def sheet_tree(idx: int):
        ent = trees.get(idx)
        if ent is None or ent[0] != sheet_version[idx]:
            placed = placed_by_sheet[idx]
            polys = [p for p, *_ in placed]
            # cached bounds of the placed parts: the bbox clearance
            # filter below reads them as one vectorised array instead of
            # one Python .bounds call per neighbour per try
            bounds = (np.array([p[1:] for p in placed], dtype=float)
                      if polys else np.empty((0, 4)))
            ent = (sheet_version[idx], STRtree(polys) if polys else None,
                   polys, bounds)
            trees[idx] = ent
        return ent

    def add_anchors(idx: int, tp: Polygon):
        minx, miny, maxx, maxy = tp.bounds
        pts = [(minx, miny, 0, 0, 0), (minx, maxy, 0, 0, 0),
               (maxx, miny, 0, 0, 0), (maxx, maxy, 0, 0, 0)]
        for ring in tp.interiors:
            hole = Polygon(ring)
            hw, hh = bbox(hole)
            c = hole.centroid
            pts.append((c.x, c.y, 1, hw, hh))
            rp = hole.representative_point()
            pts.append((rp.x, rp.y, 1, hw, hh))
        merged = set(anchors_by_sheet[idx]) | set(pts)
        anchors_by_sheet[idx] = sorted(merged, key=lambda p: (-p[1], p[0]))

    # per candidate polygon: shell + hole coordinate arrays, so a try can
    # build the moved polygon directly from a shifted numpy array (one add
    # + one GEOS construction) instead of shapely.affinity's per-coordinate
    # transform callback
    cand_geo: dict = {}

    def cand_geometry(poly: Polygon):
        ent = cand_geo.get(poly)
        if ent is None:
            shell = np.asarray(poly.exterior.coords, dtype=float)
            holes = [np.asarray(r.coords, dtype=float)
                     for r in poly.interiors]
            ent = (shell, holes)
            cand_geo[poly] = ent
        return ent

    def moved_polygon(poly: Polygon, dx: float, dy: float) -> Polygon:
        """poly translated by (dx, dy), built straight from the cached
        coordinate arrays - measurably cheaper than affinity.translate,
        which re-transforms the coordinates through a Python callback."""
        shell, holes = cand_geometry(poly)
        if holes:
            return shapely.polygons(
                [shapely.linearrings(shell + (dx, dy))],
                [[shapely.linearrings(h + (dx, dy)) for h in holes]])[0]
        return shapely.polygons([shapely.linearrings(shell + (dx, dy))])[0]

    def register(idx: int, poly: Polygon, dx: float, dy: float):
        tp = translate(poly, dx, dy)
        placed_by_sheet[idx].append((tp, *tp.bounds))
        pw, ph = bbox(poly)
        free_area[idx] -= pw * ph
        add_anchors(idx, tp)

    def blf_try(idx: int, cands: list, hollow_only: bool = False,
                pk: tuple = None):
        """Exact bottom-left-fill try on sheet idx; returns (poly, dx, dy).

        Anchors of mode 0 align the part's top-left corner, mode 1 centres
        the part on the anchor (used for hollow interiors)."""
        if sheet_version[idx] == fail_ver.get((pk, idx)):
            return None
        allow_positions = not (
            not hollow_only and free_area[idx] < min(c[1] * c[2] for c in cands))
        failed = blf_fail_cache.setdefault(idx, set())
        tested_any = False
        # candidate bounds once per try: the anchor loop below reads
        # them for every anchor, and shapely recomputes .bounds on
        # every call
        cbounds = [c[0].bounds for c in cands]
        for ax, ay, mode, hw, hh in anchors_by_sheet[idx]:
            if (hollow_only or not allow_positions) and mode != 1:
                continue
            tested_any = True
            for ci, (poly, w, h, _deg) in enumerate(cands):
                ck = (pk, ax, ay, mode, hw, hh, ci, hollow_only)
                if ck in failed:
                    continue
                if mode == 1 and (w > hw - 2 * margin or h > hh - 2 * margin):
                    continue
                minx, miny, _maxx, maxy = cbounds[ci]
                if mode == 1:
                    dx = ax - (minx + w / 2.0)
                    dy = ay - (miny + h / 2.0)
                else:
                    dx, dy = ax - minx, ay - maxy
                x0, y0, x1, y1 = dx + minx, dy + miny, dx + minx + w, dy + miny + h
                if (x0 < margin - 1e-9 or y0 < margin - 1e-9
                        or x1 > sheet_w - margin + 1e-9
                        or y1 > sheet_h - margin + 1e-9):
                    continue
                _, tree, tpolys, tbounds = sheet_tree(idx)
                if tree is not None:
                    nb = tree.query(box(x0 - margin, y0 - margin,
                                        x1 + margin, y1 + margin))
                    # bbox clearance first, over the placed parts'
                    # cached bounds: a neighbour that is a margin apart
                    # in x or y can never collide (true distance >=
                    # bbox-gap distance), so only survivors pay for the
                    # exact dwithin check
                    close = []
                    for gi in nb:
                        gb = tbounds[gi]
                        ddx = gb[0] - x1
                        if ddx < 0.0:
                            ddx = x0 - gb[2]
                            if ddx < 0.0:
                                ddx = 0.0
                        ddy = gb[1] - y1
                        if ddy < 0.0:
                            ddy = y0 - gb[3]
                            if ddy < 0.0:
                                ddy = 0.0
                        if ddx * ddx + ddy * ddy < thresh * thresh:
                            close.append(gi)
                    if close:
                        # build the moved polygon only now: most tries die
                        # in the bbox filter above and never need it
                        tp = moved_polygon(poly, dx, dy)
                        for gi in close:
                            if shapely.dwithin(tpolys[gi], tp, dwithin_r):
                                failed.add(ck)
                                break
                        else:
                            return poly, dx, dy, cands[ci][3]
                        continue
                    return poly, dx, dy, cands[ci][3]
        if not tested_any:
            fail_ver[(pk, idx)] = sheet_version[idx]
        return None

    def new_shelf_top(sheet: Sheet) -> float:
        sheet_shelves = [s for s in shelves if s["sheet"] is sheet]
        if not sheet_shelves:
            return sheet_h - margin
        last = sheet_shelves[-1]
        return last["y"] - last["h"] - margin

    def place(part, cand, shelf):
        poly, w, h, deg = cand
        minx, _, _, maxy = poly.bounds
        dx = shelf["cursor_x"] - minx
        dy = shelf["y"] - maxy
        # poly may be a rotated variant - store it (with the rotation angle)
        # so exports use the same orientation the placement was computed for.
        shelf["sheet"].parts.append(Placed(
            Part(part.layer, part.z, poly, part.label, part.mirrored,
                 part.tag, part.cs_family, part.cs_offset),
            dx, dy, deg))
        register(shelf["idx"], poly, dx, dy)
        shelf["cursor_x"] += w + margin

    def bump(idx: int):
        sheet_version[idx] += 1

    too_big: list[tuple[int, float, float]] = []
    for part, cands, best, w, h in entries:
        if best is None:
            too_big.append((part.layer, w, h))
            continue
        placed = False
        # first fit: earliest existing shelf with room for this part
        for shelf in shelves:
            if h > shelf["h"] + 1e-9:
                continue
            remaining = sheet_w - margin - shelf["cursor_x"]
            fits = [c for c in cands
                    if c[1] <= remaining + 1e-9 and c[2] <= shelf["h"] + 1e-9]
            if fits:
                place(part, min(fits, key=lambda c: (c[1], c[1] * c[2])), shelf)
                placed = True
                break
        if placed:
            continue
        # no existing shelf: open a new shelf on the first sheet that has
        # vertical room left, otherwise on a fresh sheet
        for sheet in list(sheets) + [None]:
            if sheet is None:
                idx = new_sheet()
                sheet = sheets[idx]
            else:
                idx = sheets.index(sheet)
            top = new_shelf_top(sheet)
            # A fresh shelf starts at cursor_x = margin, so a candidate
            # must also fit the usable width - not just the height below
            # the shelf top. Without this check a small-area candidate
            # wider than usable_w (e.g. a long diagonal at one of the
            # rotation angles) was placed with its bbox past the sheet
            # edge even though another angle would have fit.
            fits = [c for c in cands if c[1] <= usable_w + 1e-9
                    and top - c[2] >= margin - 1e-9]
            if fits:
                cand = min(fits, key=lambda c: (round(c[1] * c[2], 6), c[2]))
                shelf = {"idx": idx, "sheet": sheet, "y": top, "h": cand[2],
                         "cursor_x": margin}
                shelves.append(shelf)
                place(part, cand, shelf)
                placed = True
                break
        if not placed:
            too_big.append((part.layer, w, h))

    if too_big:
        layers = sorted({layer for layer, _, _ in too_big})
        shown = ", ".join(str(layer) for layer in layers[:5])
        if len(layers) > 5:
            shown += f", … ({len(layers)} layers total)"
        w_max = max(w for _, w, _ in too_big)
        h_max = max(h for _, _, h in too_big)
        raise SystemExit(
            _("{n} part(s) do not fit on the sheet ({uw:.1f} x {uh:.1f} mm "
              "usable), e.g. layers {layers}. The largest part needs "
              "{w:.1f} x {h:.1f} mm, so the sheet must be at least "
              "{sw:.1f} x {sh:.1f} mm (incl. {m:g} mm margins). Increase "
              "--sheet-width/--sheet-height or scale the model down.").format(
                  n=len(too_big), uw=usable_w, uh=usable_h, layers=shown,
                  w=w_max, h=h_max, sw=w_max + 2 * margin, sh=h_max + 2 * margin,
                  m=margin)
        )

    # Phase 2: move parts into free space on other sheets, then drop sheets
    # that became empty. Sweep 1 consolidates earlier-ward (any free spot),
    # sweep 2 fills hollow interiors of later sheets. A part never returns
    # to a sheet it already visited, which keeps the passes finite.
    visited: dict = {}
    for idx, s in enumerate(sheets):
        for p in s.parts:
            visited.setdefault(_part_key(p.part), set()).add(idx)

    # Phase 2 candidates are always built from the original (unrotated)
    # model polygon with ABSOLUTE angles, so a candidate's `deg` is the
    # part's final orientation. This keeps Placed.rot consistent with the
    # placed polygon (poly == rotate_poly(base, rot)) for the label
    # transform, and makes the candidate cache keyed by (layer, z) valid.
    orig_poly = {_part_key(p): p.polygon for p in parts}
    cands_cache: dict = {}

    def build_cands(part):
        key = _part_key(part)
        if key not in cands_cache:
            base = orig_poly[key]
            cands = []
            for deg in (ROTATION_STEPS if rotate else (0,)):
                poly = rotate_poly(base, deg)
                w, h = bbox(poly)
                cands.append((poly, w, h, deg))
            cands.sort(key=lambda c: (round(c[1] * c[2], 6), c[2]))
            cands_cache[key] = cands
        return cands_cache[key]

    def try_move(src, placed_item, cands, dsts, hollow_only):
        src_sheet = sheets[src]
        key = _part_key(placed_item.part)
        seen = visited.setdefault(key, set())
        for dst in dsts:
            if dst == src or dst in seen or not sheets[dst].parts:
                continue
            res = blf_try(dst, cands, hollow_only, key)
            if res:
                poly, dx, dy, deg = res
                src_sheet.parts.remove(placed_item)
                bump(src)
                blf_fail_cache[src] = set()
                new_placed = []
                for p in src_sheet.parts:
                    tp = translate(p.part.polygon, p.x, p.y)
                    new_placed.append((tp, *tp.bounds))
                placed_by_sheet[src] = new_placed
                # Phase-2 candidates carry ABSOLUTE angles (built from the
                # original model polygon), so `deg` is the final orientation
                # and must not be accumulated.
                sheets[dst].parts.append(
                    Placed(Part(placed_item.part.layer, placed_item.part.z,
                                poly, placed_item.part.label,
                                placed_item.part.mirrored,
                                placed_item.part.tag,
                                placed_item.part.cs_family,
                                placed_item.part.cs_offset),
                           dx, dy, deg))
                register(dst, poly, dx, dy)
                bump(dst)
                seen.add(dst)
                return True
        return False

    for _round in range(phase2_rounds):
        moved = False
        # consolidation: move parts of later sheets into free shelf space
        for src in range(int(len(sheets) * consolidate_from), len(sheets)):
            for placed_item in sorted(
                    list(sheets[src].parts),
                    key=lambda p: bbox(p.part.polygon)[0] * bbox(p.part.polygon)[1]):
                if try_move(src, placed_item, build_cands(placed_item.part),
                            range(src), False):
                    moved = True
        # hollow interiors: both directions, cheap (few anchors per sheet)
        for src in range(len(sheets) - 1, -1, -1):
            for placed_item in sorted(
                    list(sheets[src].parts),
                    key=lambda p: bbox(p.part.polygon)[0] * bbox(p.part.polygon)[1]):
                dsts = (list(range(src)) + list(range(src + 1, len(sheets))))
                if try_move(src, placed_item, build_cands(placed_item.part),
                            dsts, True):
                    moved = True
        if not moved:
            break
    sheets = [s for s in sheets if s.parts]
    for i, s in enumerate(sheets):
        s.index = i + 1
    return sheets


NEST_VARIANTS = (
    {},
    {"sort_mode": "max_dim"},
    {"sort_mode": "tallest"},
    {"sort_mode": "perimeter"},
    {"consolidate_from": 0.75},
    {"sort_mode": "max_dim", "consolidate_from": 0.75},
    {"sort_mode": "tallest", "consolidate_from": 0.75},
    {"sort_mode": "perimeter", "consolidate_from": 0.75},
)


def _nest_variant(payload):
    """Run one nesting strategy; used as a multiprocessing worker."""
    parts, sheet_w, sheet_h, margin, options = payload
    start = time.perf_counter()
    try:
        sheets = nest(parts, sheet_w, sheet_h, margin, rotate=True, **options)
    except SystemExit as exc:
        return None, None, time.perf_counter() - start, str(exc)
    return len(sheets), sheets, time.perf_counter() - start, None


def nest_parallel(parts: list[Part], sheet_w: float, sheet_h: float,
                  margin: float, workers: int) -> list[Sheet]:
    """Run NEST_VARIANTS in parallel worker processes and return the layout
    with the fewest sheets. Ties keep the earlier variant (the default one
    first), so results stay reproducible and are never worse than a plain
    nest() call."""
    # Only run as many strategies as we have workers for: every variant
    # costs about as much as the default, so this keeps the wall time at
    # roughly one sequential nest() run.
    variants = NEST_VARIANTS[:max(1, workers)]
    payloads = [(parts, sheet_w, sheet_h, margin, options)
                for options in variants]
    procs = len(variants)
    if "fork" in multiprocessing.get_all_start_methods():
        ctx = multiprocessing.get_context("fork")
    else:
        ctx = multiprocessing.get_context()
    print(_("Nesting: trying {k} packing strategies in parallel "
            "({w} worker processes)…").format(k=len(variants), w=procs))
    start = time.perf_counter()
    with ctx.Pool(processes=procs) as pool:
        results = pool.map(_nest_variant, payloads)
    ok = [r for r in results if r[0] is not None]
    if not ok:
        raise SystemExit(results[0][3])
    best = min(ok, key=lambda r: r[0])
    winner = next(i for i, r in enumerate(results) if r is best)
    print(_("Nesting: best strategy {i} of {k}: {n} sheet(s) in {t:.1f} s").format(
        i=winner + 1, k=len(variants), n=best[0],
        t=time.perf_counter() - start))
    return best[1]


def _check_triangulation_engine():
    """trimesh needs one of the optional triangulation engines (mapbox_earcut,
    manifold3d or triangle) to extrude polygons for --reconstruct. Fail fast
    with a helpful message instead of warning once per layer."""
    for mod in ("mapbox_earcut", "manifold3d", "triangle"):
        try:
            __import__(mod)
            return
        except ImportError:
            continue
    raise SystemExit(
        _("--reconstruct needs a triangulation engine (mapbox_earcut, "
          "manifold3d or triangle) – install one with: "
          "pip install mapbox-earcut manifold3d"))


def _import_ezdxf():
    """Import ezdxf lazily – only DXF reading/writing needs it, so runs that
    only produce SVG output (or reconstruct from SVG sheets) work without it."""
    try:
        import ezdxf
    except ImportError:
        raise SystemExit(
            _("ezdxf is needed for DXF output/input – "
              "install it with: pip install ezdxf"))
    return ezdxf


def export_single_part_dxf(part: Part, path: Path, label: bool,
                           cut_color: str = "#FF0000",
                           label_color: str = "#0000FF",
                           kerf: float = 0.0,
                           meta_json: str | None = None,
                           part_data_fn=None):
    """Export one part as its own DXF, translated to the origin (y-up).

    `part_data_fn(dx, dy)` optionally returns the per-part reconstruction
    metadata for the translation the part is drawn with."""
    ezdxf = _import_ezdxf()
    doc = ezdxf.new("R2010", setup=True)
    doc.units = ezdxf.units.MM
    msp = doc.modelspace()
    doc.layers.add("CUT", color=hex_to_aci(cut_color))
    doc.layers.add("LABEL", color=hex_to_aci(label_color))
    doc.header.custom_vars.append("KERF", f"{kerf:g}")
    try:
        doc.appids.new(CS_APPID)
    except Exception:
        pass  # already registered
    poly = part.polygon
    minx, miny, _, _ = poly.bounds
    _add_polygon_dxf(msp, poly, -minx, -miny,
                     part_data_fn(-minx, -miny) if part_data_fn else None)
    if label and part.label is not None:
        text, fs, lx, ly = part.label
        msp.add_text(
            text,
            dxfattribs={"layer": "LABEL", "height": fs},
        ).set_placement((lx - minx, ly - miny),
                        align=ezdxf.enums.TextEntityAlignment.MIDDLE_CENTER)
    if meta_json is not None:
        _add_meta_point_dxf(msp, doc, meta_json)
    doc.saveas(path)


def export_single_part_svg(part: Part, path: Path, label: bool,
                           cut_color: str = "#FF0000",
                           label_color: str = "#0000FF",
                           kerf: float = 0.0,
                           meta_json: str | None = None,
                           part_data_fn=None):
    """Export one part as its own SVG with a tight viewBox, transparent
    background and the usual y-flip (model/DXF y-up, SVG y-down).

    `part_data_fn(dx, dy)` optionally returns the per-part reconstruction
    metadata for the translation the part is drawn with."""
    pad = 2.0
    minx, miny, maxx, maxy = part.polygon.bounds
    w = maxx - minx + 2 * pad
    h = maxy - miny + 2 * pad
    dx, dy = pad - minx, pad - miny
    lines = [
        '<?xml version="1.0" encoding="UTF-8"?>',
        f'<svg xmlns="http://www.w3.org/2000/svg" '
        f'xmlns:inkscape="http://www.inkscape.org/namespaces/inkscape" '
        f'width="{w:.3f}mm" height="{h:.3f}mm" viewBox="0 0 {w:.3f} {h:.3f}">',
        f'<title>Cardboard part layer {part.layer:02d}</title>',
        f'<!-- cardboard-slicer kerf={kerf:g} -->',
        f'<g id="CUT" inkscape:groupmode="layer" inkscape:label="CUT (cut)" '
        f'fill="none" stroke="{cut_color}" stroke-width="0.2">',
        _polygon_svg(part.polygon, dx, dy, h)[:-2]
        + (f' data-cs="{part_data_fn(dx, dy)}"' if part_data_fn else "")
        + '/>',
        '</g>',
    ]
    if label:
        lines.append(
            f'<g id="LABEL" inkscape:groupmode="layer" '
            f'inkscape:label="LABEL (engrave)" fill="{label_color}" '
            f'stroke="none" font-family="sans-serif" font-size="4" '
            f'text-anchor="middle" dominant-baseline="central">')
        if part.label is not None:
            text, fs, lx, ly = part.label
            cx, cy = lx + dx, h - (ly + dy)
            lines.append(
                f'<text x="{cx:.2f}" y="{cy:.2f}" font-size="{fs}">{text}</text>')
        lines.append('</g>')
    if meta_json is not None:
        lines.append(f'<metadata id="cardboard-slicer">{meta_json}</metadata>')
    lines.append('</svg>')
    path.write_text("\n".join(lines), encoding="utf-8")


_SVG_VIEWBOX_RE = re.compile(r'viewBox="0 0 ([\d.]+) ([\d.]+)"')
_SVG_PATH_RE = re.compile(r'<path d="([^"]+)"([^>]*?)/>')
_SVG_DATACS_RE = re.compile(r'data-cs="([^"]*)"')
_SVG_META_RE = re.compile(
    r'<metadata id="cardboard-slicer">(.*?)</metadata>', re.S)
_SVG_TEXT_RE = re.compile(
    r'<text x="([-.\d]+)" y="([-.\d]+)"[^>]*>([^<]+)</text>')
_COORD_RE = re.compile(r'[ML]\s+(-?[\d.]+)\s+(-?[\d.]+)')
_LABEL_RE = re.compile(r'^L?(\d+)(?:\s+z=(-?[\d.]+)mm)?')


def _sanitize(poly: Polygon) -> Polygon:
    """Repair a self-intersecting polygon (rings rounded to 2 decimals in
    the SVG/DXF export can bow-tie) and drop degenerate interior rings
    (zero-area slivers break the triangulation when extruding). Returns
    the largest valid part."""
    if not poly.is_valid:
        fixed = make_valid(poly)
        parts = [g for g in getattr(fixed, "geoms", [fixed])
                 if g.geom_type == "Polygon"]
        if parts:
            poly = max(parts, key=lambda g: g.area)
    rings = [r for r in poly.interiors
             if len(r.coords) >= 4 and Polygon(r).area > 0.01]
    if len(rings) != len(poly.interiors):
        poly = Polygon(poly.exterior, rings)
    return poly


def _parse_cut_path(d: str, sheet_h: float) -> Polygon | None:
    """Parse one exported CUT path (M/L/Z subpaths in y-down SVG space)
    into a shapely polygon in model coordinates (y flipped back up).
    The first subpath is the exterior, the rest are holes."""
    rings = []
    for sub in d.split("M"):
        pts = [(float(x), sheet_h - float(y))
               for x, y in _COORD_RE.findall(sub)]
        if len(pts) >= 3:
            if pts[0] == pts[-1]:
                pts.pop()
            rings.append(pts)
    if not rings:
        return None
    return _sanitize(orient(Polygon(rings[0], rings[1:]), 1.0))


def parse_sheet_svg(path: Path) -> list[tuple[Polygon, str | None, Point | None,
                                           str | None]]:
    """Parse one exported SVG (sheet or single part) into
    (polygon, label, label anchor, part metadata) tuples with polygons in
    model coordinates.

    The label text ("L13 z=60.0mm", "L13" or "13") is assigned to the part
    whose area contains the text anchor point; parts without a readable
    label get None. The anchor is the text centre in model coordinates - it
    marks the readable orientation of the label (always the top of the
    contour in the model frame) and serves as the exact 180 degree oracle
    when restoring the layer orientation. The per-part metadata (interlock
    mode, `data-cs` attribute) maps the nested contour back into its plane
    frame; None for stacked-mode exports."""
    text = path.read_text(encoding="utf-8")
    vb = _SVG_VIEWBOX_RE.search(text)
    if not vb:
        raise SystemExit(
            _("Could not parse {f} \u2013 no viewBox found.").format(f=path))
    sheet_h = float(vb.group(2))
    polys = []
    for _d, attrs in _SVG_PATH_RE.findall(text):
        p = _parse_cut_path(_d, sheet_h)
        if p is None or p.is_empty:
            continue
        m = _SVG_DATACS_RE.search(attrs)
        polys.append((p, m.group(1) if m else None))
    pairs = [(poly, None, None, data) for poly, data in polys]
    for x_s, y_s, label in _SVG_TEXT_RE.findall(text):
        mx, my = float(x_s), sheet_h - float(y_s)
        pt = Point(mx, my)
        for i, (poly, lab, _a, data) in enumerate(pairs):
            if lab is None and poly.covers(pt):
                pairs[i] = (poly, label.strip(), pt, data)
                break
    return pairs


def parse_sheet_dxf(path: Path) -> list[tuple[Polygon, str | None, Point | None,
                                            str | None]]:
    """Parse one exported DXF sheet into (polygon, label, anchor, part
    metadata) tuples in model coordinates (DXF is y-up like the model, so
    no flip is needed). Cut contours are closed LWPOLYLINEs on layer CUT,
    labels are TEXT entities on layer LABEL. Rings are grouped into parts
    by even-odd containment, so parts nested inside the hollow of another
    part work. Per-part reconstruction metadata comes from the exterior
    ring's XDATA (interlock mode; None for stacked-mode exports)."""
    ezdxf = _import_ezdxf()
    try:
        doc = ezdxf.readfile(path)
    except Exception as exc:
        raise SystemExit(
            _("Could not read {f}: {e}").format(f=path, e=exc))
    msp = doc.modelspace()

    def xdata_str(e) -> str | None:
        try:
            tags = e.get_xdata(CS_APPID)
        except Exception:
            return None
        return "".join(t[1] for t in tags if t[0] == 1000) or None

    rings: list[Polygon] = []
    ring_data: list[str | None] = []
    for e in msp.query("LWPOLYLINE"):
        if e.dxf.layer != "CUT" or not e.closed:
            continue
        pts = list(e.get_points("xy"))
        if len(pts) >= 3:
            ring = Polygon(pts)
            if not ring.is_empty:
                rings.append(ring)
                ring_data.append(xdata_str(e))
    # Sort rings (largest first) TOGETHER with their metadata - sorting
    # the rings alone would leave ring_data in file order and silently
    # hand every part another part's reconstruction metadata.
    pairs_rd = sorted(zip(rings, ring_data), key=lambda rd: -rd[0].area)
    rings = [r for r, _d in pairs_rd]
    ring_data = [d for _r, d in pairs_rd]
    # Group rings by nesting depth parity: depth 0 = part exterior,
    # depth 1 = hole, depth 2 = exterior of a part nested inside another
    # part's hollow, and so on. Even-odd against part exteriors alone
    # would swallow parts nested inside hollows.
    reps = [r.representative_point() for r in rings]
    parent = [None] * len(rings)
    for i, r in enumerate(rings):
        best = None
        for j, o in enumerate(rings):
            if j != i and o.area > r.area and o.contains(reps[i]):
                if best is None or rings[j].area < rings[best].area:
                    best = j
        parent[i] = best
    part_of_ring: dict[int, int] = {}
    parts: list[tuple[Polygon, list, str | None]] = []
    for i, r in enumerate(rings):
        d, k = 0, i
        while parent[k] is not None:
            d += 1
            k = parent[k]
        if d % 2 == 0:
            part_of_ring[i] = len(parts)
            parts.append((r, [], ring_data[i]))
        else:
            parts[part_of_ring[parent[i]]][1].append(r.exterior)
    pairs = [(_sanitize(Polygon(ext.exterior, holes)), None, None, data)
             for ext, holes, data in parts]
    for e in msp.query("TEXT MTEXT"):
        if e.dxf.layer != "LABEL":
            continue
        if e.dxftype() == "TEXT":
            label = e.dxf.text
            pos = e.dxf.get("align_point", None)
            if pos is None or (abs(pos[0]) + abs(pos[1]) < 1e-9):
                pos = e.dxf.insert
        else:
            label = e.text
            pos = e.dxf.insert
        pt = Point(pos[0], pos[1])
        for i, (poly, lab, _a, data) in enumerate(pairs):
            if lab is None and poly.covers(pt):
                pairs[i] = (poly, label.strip(), pt, data)
                break
    return pairs


_KERF_SVG_RE = re.compile(r'cardboard-slicer kerf=([-\d.eE+]+)')


def _sheet_kerf(paths: list[Path]) -> float:
    """Read the kerf value the sheets were exported with (0 for sheets
    without a marker, e.g. from older versions)."""
    for p in paths[:1]:
        try:
            if p.suffix == ".svg":
                m = _KERF_SVG_RE.search(p.read_text(encoding="utf-8"))
                if m:
                    return float(m.group(1))
            else:
                ezdxf = _import_ezdxf()
                doc = ezdxf.readfile(p)
                return float(doc.header.custom_vars.get("KERF", 0.0))
        except Exception:
            pass
    return 0.0


def _read_sheet_meta(svg_dir: Path) -> dict | None:
    """Read the global reconstruction metadata written by the interlock
    exporter: the ``<metadata id="cardboard-slicer">`` block from the first
    SVG sheet, or the chunked XDATA of the META point from the first DXF
    sheet. Returns None when no metadata is present (stacked-mode export)."""
    try:
        svg = next(iter(sorted(svg_dir.glob("*.svg"))), None)
        if svg is not None:
            text = svg.read_text(encoding="utf-8", errors="replace")
            m = _SVG_META_RE.search(text)
            if m:
                return json.loads(m.group(1))
        dxf = next(iter(sorted(svg_dir.glob("*.dxf"))), None)
        if dxf is not None:
            ezdxf = _import_ezdxf()
            doc = ezdxf.readfile(dxf)
            for e in doc.modelspace().query("POINT"):
                if e.dxf.layer != "META":
                    continue
                try:
                    tags = e.get_xdata(CS_APPID)
                except Exception:
                    continue
                joined = "".join(t[1] for t in tags if t[0] == 1000)
                if joined:
                    return json.loads(joined)
    except Exception:
        return None
    return None


def _widest_segment(geom) -> tuple[float, float, float]:
    """Widest segment of a horizontal slice geometry: (length, x-centre, y)."""
    if geom.is_empty:
        return 0.0, 0.0, 0.0
    parts = getattr(geom, "geoms", [geom])
    best = (0.0, 0.0, 0.0)
    for g in parts:
        if not isinstance(g, LineString) or len(g.coords) < 2:
            continue
        (x1, y1), (x2, y2) = g.coords[0], g.coords[-1]
        length = math.hypot(x2 - x1, y2 - y1)
        if length > best[0]:
            best = (length, (x1 + x2) / 2.0, y1)
    return best


def _label_band_fit(geom, text: str, max_fs: float):
    """Scan the allowed geometry top-down for a horizontal band that fits
    `text`; returns (fs, x, y) or None."""
    pad = 0.5
    fs = max_fs
    while fs >= 1.2:
        half_h = fs / 2.0 + pad
        band = geom.buffer(-half_h, join_style=2)
        if not band.is_empty and band.area > 0:
            minx, miny, maxx, maxy = band.bounds
            need = len(text) * 0.62 * fs
            y = maxy
            step = max(0.25, (maxy - miny) / 40.0)
            while y >= miny:
                length, cx, _ = _widest_segment(
                    band.intersection(LineString([(minx, y), (maxx, y)])))
                if length >= need:
                    return round(fs, 2), round(cx, 2), round(y, 2)
                y -= step
        fs -= 0.25
    return None


def _freest_spot(geom) -> tuple[float, float, float] | None:
    """Freest spot of a geometry: (distance to the boundary, x, y) of its
    pole of inaccessibility (largest polygon component)."""
    if geom.is_empty or geom.area <= 0:
        return None
    g = geom
    if hasattr(g, "geoms"):
        polys = [p for p in g.geoms if p.geom_type == "Polygon" and not p.is_empty]
        if not polys:
            return None
        g = max(polys, key=lambda p: p.area)
    try:
        pt = polylabel(g, tolerance=max(0.1, math.sqrt(g.area) / 200.0))
    except Exception:
        pt = g.representative_point()
    d = g.exterior.distance(pt)
    for ring in g.interiors:
        d = min(d, Polygon(ring).exterior.distance(pt))
    return d, pt.x, pt.y


def plan_label(poly: Polygon, part: Part, cover,
               warn_outside_cover: list,
               texts: list[str] | None = None) -> \
        tuple[str, float, float, float] | None:
    """Plan the label of one part BEFORE nesting, in model coordinates.

    The label must disappear once the model is glued together, so the
    allowed area is the part contour intersected with the cover contour of
    the layer that hides this face (`cover`; None = no cover restriction,
    e.g. a deliberately visible top label). The text sits at the top of the
    allowed area. Fallback chain: full text -> "L13" -> "13" -> freest spot
    of the allowed area -> whole contour (with a console hint). A label is
    never omitted.

    `texts` overrides the default stacked-mode label texts (used by the
    interlock mode, whose plates are identified by tags like "A01")."""
    if texts is None:
        texts = [
            "L{layer:02d} z={z:.1f}mm".format(layer=part.layer, z=part.z),
            "L{layer:02d}".format(layer=part.layer),
            str(part.layer),
        ]
    allowed = None
    if cover is not None:
        allowed = poly.intersection(cover)
        if allowed.is_empty or allowed.area <= 0:
            allowed = None
    if allowed is not None:
        for text in texts:
            fit = _label_band_fit(allowed, text, 4.0)
            if fit:
                return text, *fit
        spot = _freest_spot(allowed)
        if spot is not None:
            d, x, y = spot
            text = texts[-1]
            fs = max(1.0, min(4.0, 2.0 * d / max(0.62 * len(text), 1.0)))
            return text, round(fs, 2), round(x, 2), round(y, 2)
    # Last resort: anywhere on the contour (old behaviour). The label may
    # stay visible after assembly - tell the user.
    for text in texts:
        fit = _label_band_fit(poly, text, 4.0)
        if fit:
            warn_outside_cover.append(part.layer)
            return text, *fit
    spot = _freest_spot(poly)
    if spot is not None:
        d, x, y = spot
        warn_outside_cover.append(part.layer)
        text = texts[-1]
        fs = max(1.0, min(4.0, 2.0 * d / max(0.62 * len(text), 1.0)))
        return text, round(fs, 2), round(x, 2), round(y, 2)
    return None


def _label_xy(placed: Placed) -> tuple[str, float, float, float] | None:
    """Placed label of a part: (text, fs, x, y) in sheet coordinates.

    The label was planned in model coordinates before nesting; the nesting
    rotation `rot` and the placement translation map it onto the sheet. A
    label rotated about its own anchor keeps that anchor as its centre, so
    only the position is transformed here - the callers add the text
    rotation."""
    if placed.part.label is None:
        return None
    text, fs, lx, ly = placed.part.label
    a = math.radians(placed.rot)
    ca, sa = math.cos(a), math.sin(a)
    x = lx * ca - ly * sa + placed.x
    y = lx * sa + ly * ca + placed.y
    return text, fs, x, y


# XDATA application id used for the interlock reconstruction metadata in
# DXF files (registered in the APPID table, attached to cut polylines and
# to a META point carrying the global plan as chunked JSON strings).
CS_APPID = "CARDBOARD_SLICER"
# XDATA strings are limited to 255 bytes - chunk the global metadata JSON.
_XDATA_CHUNK = 200


def _xdata_chunks(text: str) -> list:
    """Split `text` into <=200-char XDATA strings (group code 1000)."""
    return [(1000, text[i:i + _XDATA_CHUNK])
            for i in range(0, len(text), _XDATA_CHUNK)]


def _add_meta_point_dxf(msp, doc, meta_json: str):
    """Attach the global reconstruction metadata to an invisible-ish POINT
    on a dedicated META layer (parsers only look at CUT/LABEL, so this is
    ignored by every other consumer)."""
    if "META" not in doc.layers:
        doc.layers.add("META", color=8)
    pt = msp.add_point((0.0, 0.0), dxfattribs={"layer": "META"})
    pt.set_xdata(CS_APPID, _xdata_chunks(meta_json))


def export_dxf(sheet: Sheet, path: Path, label: bool,
               cut_color: str = "#FF0000", label_color: str = "#0000FF",
               kerf: float = 0.0,
               meta_json: str | None = None,
               part_data: list[str | None] | None = None):
    """Export one sheet as DXF (y-up, millimetre units)."""
    ezdxf = _import_ezdxf()
    doc = ezdxf.new("R2010", setup=True)
    doc.units = ezdxf.units.MM
    msp = doc.modelspace()
    doc.layers.add("CUT", color=hex_to_aci(cut_color))
    doc.layers.add("LABEL", color=hex_to_aci(label_color))
    doc.header.custom_vars.append("KERF", f"{kerf:g}")
    try:
        doc.appids.new(CS_APPID)
    except Exception:
        pass  # already registered
    for i, placed in enumerate(sheet.parts):
        poly = placed.part.polygon
        data = (part_data[i] if part_data is not None
                and i < len(part_data) else None)
        _add_polygon_dxf(msp, poly, placed.x, placed.y, data)
    if label:
        for placed in sheet.parts:
            lbl = _label_xy(placed)
            if lbl is None:
                continue
            text, fs, cx, cy = lbl
            msp.add_text(
                text,
                dxfattribs={"layer": "LABEL", "height": fs,
                            "rotation": placed.rot},
            ).set_placement((cx, cy), align=ezdxf.enums.TextEntityAlignment.MIDDLE_CENTER)
    if meta_json is not None:
        _add_meta_point_dxf(msp, doc, meta_json)
    doc.saveas(path)


def _add_polygon_dxf(msp, poly: Polygon, dx: float, dy: float,
                     data: str | None = None):
    # Round to the same precision the SVG export uses (3 decimals):
    # full float64 coordinates survive an STL round trip badly, because
    # float32 quantisation can merge almost-identical vertices into
    # degenerate faces.
    pts = [(round(x + dx, 3), round(y + dy, 3)) for x, y in poly.exterior.coords]
    ext = msp.add_lwpolyline(pts, dxfattribs={"layer": "CUT", "closed": True})
    # Per-part reconstruction metadata rides on the exterior ring's XDATA
    # (interlock mode; the parser reads it back to map the nested contour
    # into its plane frame).
    if data is not None:
        ext.set_xdata(CS_APPID, _xdata_chunks(data))
    for ring in poly.interiors:
        pts = [(round(x + dx, 3), round(y + dy, 3)) for x, y in ring.coords]
        msp.add_lwpolyline(pts, dxfattribs={"layer": "CUT", "closed": True})


def export_svg(sheet: Sheet, path: Path, sheet_w: float, sheet_h: float,
               label: bool,
               cut_color: str = "#FF0000", label_color: str = "#0000FF",
               kerf: float = 0.0,
               meta_json: str | None = None,
               part_data: list[str | None] | None = None):
    """SVG export with a y-flip: model and DXF y point up, SVG y points down –
    mirror on export so both views show the same orientation."""
    return _export_svg_inner(sheet, path, sheet_w, sheet_h, label,
                             cut_color, label_color, kerf,
                             meta_json, part_data)


def _export_svg_inner(sheet: Sheet, path: Path, sheet_w: float, sheet_h: float,
                      label: bool,
                      cut_color: str = "#FF0000", label_color: str = "#0000FF",
                      kerf: float = 0.0,
                      meta_json: str | None = None,
                      part_data: list[str | None] | None = None):
    lines = [
        '<?xml version="1.0" encoding="UTF-8"?>',
        f'<svg xmlns="http://www.w3.org/2000/svg" '
        f'xmlns:inkscape="http://www.inkscape.org/namespaces/inkscape" '
        f'width="{sheet_w}mm" height="{sheet_h}mm" '
        f'viewBox="0 0 {sheet_w} {sheet_h}">',
        f'<title>Cardboard sheet {sheet.index:02d}</title>',
        f'<!-- cardboard-slicer kerf={kerf:g} -->',
        f'<g id="CUT" inkscape:groupmode="layer" inkscape:label="CUT (cut)" '
        f'fill="none" stroke="{cut_color}" stroke-width="0.2">',
    ]
    for i, placed in enumerate(sheet.parts):
        poly = placed.part.polygon
        # Per-part reconstruction metadata (interlock mode): written as a
        # data attribute on the part's path so --reconstruct can map the
        # nested/rotated sheet contour back into its plane frame.
        data = (f' data-cs="{part_data[i]}"'
                if part_data is not None and i < len(part_data)
                and part_data[i] is not None else "")
        lines.append(_polygon_svg(poly, placed.x, placed.y, sheet_h)[:-2]
                     + data + '/>')
    lines.append("</g>")
    if label:
        lines.append(f'<g id="LABEL" inkscape:groupmode="layer" '
                     f'inkscape:label="LABEL (engrave)" fill="{label_color}" '
                     f'stroke="none" font-family="sans-serif" font-size="4" '
                     f'text-anchor="middle" dominant-baseline="central">')
        for placed in sheet.parts:
            lbl = _label_xy(placed)
            if lbl is None:
                continue
            text, fs, cx, cy = lbl
            cy = sheet_h - cy
            # SVG y points down, so the model-frame CCW rotation appears
            # mirrored: rotate by -rot about the text anchor.
            tr = (f' transform="rotate({-placed.rot:.2f} {cx:.2f} {cy:.2f})"'
                  if placed.rot else "")
            lines.append(
                f'<text x="{cx:.2f}" y="{cy:.2f}" font-size="{fs}"'
                f'{tr}>{text}</text>'
            )
        lines.append("</g>")
    # Global reconstruction metadata (interlock mode): a JSON blob that
    # --reconstruct reads to rebuild the plane families without the mesh.
    if meta_json is not None:
        lines.append(f'<metadata id="cardboard-slicer">{meta_json}</metadata>')
    lines.append("</svg>")
    path.write_text("\n".join(lines), encoding="utf-8")


def _polygon_svg(poly: Polygon, dx: float, dy: float, height: float) -> str:
    def ring_path(ring) -> str:
        pts = [(x + dx, height - (y + dy)) for x, y in ring.coords]
        d = f"M {pts[0][0]:.3f} {pts[0][1]:.3f} "
        d += " ".join(f"L {x:.3f} {y:.3f}" for x, y in pts[1:])
        return d + " Z"

    d = ring_path(poly.exterior)
    for ring in poly.interiors:
        d += " " + ring_path(ring)
    return f'<path d="{d}" fill-rule="evenodd"/>'


def hex_to_aci(hex_color: str) -> int:
    """Closest DXF indexed color (ACI) for a hex color code."""
    rgb = tuple(int(hex_color[i:i + 2], 16) for i in (1, 3, 5))
    palette = {
        1: (255, 0, 0), 2: (255, 255, 0), 3: (0, 255, 0), 4: (0, 255, 255),
        5: (0, 0, 255), 6: (255, 0, 255), 7: (255, 255, 255),
    }
    return min(palette, key=lambda c: sum((a - b) ** 2 for a, b in zip(palette[c], rgb)))


def normalize_color(value: str, name: str) -> str:
    """Accept '#RRGGBB', 'RRGGBB' or simple color names."""
    names = {
        "red": "#FF0000", "blue": "#0000FF", "green": "#00FF00", "black": "#000000",
        "white": "#FFFFFF", "yellow": "#FFFF00", "cyan": "#00FFFF",
        "magenta": "#FF00FF", "orange": "#FF7F00",
    }
    v = value.strip()
    if v.lower() in names:
        v = names[v.lower()]
    if not v.startswith("#"):
        v = "#" + v
    if len(v) != 7 or any(c not in "0123456789abcdefABCDEF" for c in v[1:]):
        raise SystemExit(
            _("Invalid value for {name}: '{value}' – expected #RRGGBB or a color "
              "name.").format(name=name, value=value)
        )
    return v.upper()


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description=_("Slice a 3D model into lasercut layers for stacked "
                      "cardboard construction.")
    )
    parser.add_argument("input", nargs="?", type=Path, default=None,
                        help=_("Input file: STL, OBJ or PLY (not needed with "
                               "--reconstruct)"))
    parser.add_argument("--reconstruct", type=Path, default=None, metavar=_("DIR"),
                        help=_("Rebuild a 3D model from the exported SVG files "
                               "in DIR instead of slicing"))
    parser.add_argument("--model", type=Path, default=None, metavar=_("FILE"),
                        help=_("Output file for --reconstruct; the extension "
                               "picks the format: stl, obj or ply "
                               "(default: next to the sheets, i.e. "
                               "<DIR>/reconstructed.stl; --output-dir moves it "
                               "to <output-dir>/reconstructed.stl)"))
    parser.add_argument("--thickness", type=float, default=None, metavar=_("MM"),
                        help=_("Cardboard thickness / layer spacing in mm "
                               "(default: 2; in --reconstruct mode it is "
                               "derived from the label heights)"))
    parser.add_argument("--format", nargs="+", choices=["dxf", "svg"], default=["svg"],
                        help=_("Output formats (default: svg)"))
    parser.add_argument("--output-dir", type=Path, default=Path("out"), metavar=_("DIR"),
                        help=_("Output directory (default: ./out)"))
    parser.add_argument("--sheet-width", type=float, default=600.0, metavar=_("MM"),
                        help=_("Sheet width in mm (default: 600)"))
    parser.add_argument("--sheet-height", type=float, default=400.0, metavar=_("MM"),
                        help=_("Sheet height in mm (default: 400)"))
    parser.add_argument("--margin", type=float, default=5.0, metavar=_("MM"),
                        help=_("Spacing between parts and to the sheet edge in mm (default: 5)"))
    parser.add_argument("--kerf", type=float, default=0.0, metavar=_("MM"),
                        help=_("Laser beam width in mm for kerf compensation (default: 0)"))
    parser.add_argument("--scale", type=float, default=None, metavar=_("FACTOR"),
                        help=_("Scale the model uniformly (factor)"))
    parser.add_argument("--height", type=float, default=None, metavar=_("MM"),
                        help=_("Scale the model to a target height in mm"))
    parser.add_argument("--label", action=argparse.BooleanOptionalAction, default=True,
                        help=_("Engrave layer numbering on every part (default: on)"))
    parser.add_argument("--top-label", choices=["underside", "visible", "none"],
                        default="underside", metavar=_("MODE"),
                        help=_("Where the topmost layer's label goes: underside "
                               "cuts the top layer mirrored so the label is "
                               "engraved on the hidden underside (default), "
                               "visible keeps it readable after assembly, none "
                               "omits it"))
    parser.add_argument("--layers", type=str, default=None, metavar=_("LAYERS"),
                        help=_("Only export these layers, e.g. '1,3,7-10' – for "
                               "re-cutting single contours (default: all layers)"))
    parser.add_argument("--single-parts", action=argparse.BooleanOptionalAction,
                        default=False,
                        help=_("Write each part as its own numbered file with a "
                               "tight viewBox and transparent background instead "
                               "of nesting parts on sheets (default: off)"))
    parser.add_argument("--holes", action=argparse.BooleanOptionalAction,
                        default=None,
                        help=_("Cut registration holes into the layers for "
                               "aligning the stack during assembly; hole count "
                               "and positions are chosen automatically, "
                               "--hole-position overrides (default: on)"))
    parser.add_argument("--hole-diameter", type=float, default=4.0, metavar=_("MM"),
                        help=_("Diameter of the registration holes in mm "
                               "(default: 4; also used to detect the dowel "
                               "holes in --reconstruct mode)"))
    parser.add_argument("--hole-position", type=str, default=None, metavar=_("POS"),
                        help=_("Manual registration hole position(s) in model "
                               "coordinates as x,y; two positions separated by ';' "
                               "(overrides the automatic placement)"))
    parser.add_argument("--layer", action="store_true",
                        help=_("Run in layering mode explicitly (stacked "
                               "horizontal layers). This is the default when "
                               "neither --interlock nor --unfold is given"))
    parser.add_argument("--interlock", action="store_true",
                        help=_("Build a slot-together model from two families "
                               "of (usually vertical) plates that weave "
                               "together, instead of horizontal stacked "
                               "layers"))
    parser.add_argument("--unfold", action="store_true",
                        help=_("Unfold a low-poly mesh into a foldable 2D net "
                               "(papercraft style) instead of slicing it into "
                               "layers"))
    parser.add_argument("--unfold-no-merge", action="store_true",
                        help=_("--unfold: keep every triangle as its own "
                               "facet instead of merging coplanar neighbours "
                               "into larger pieces"))
    parser.add_argument("--unfold-no-nest", action="store_true",
                        help=_("--unfold: place the nets with the simple "
                               "left-to-right shelf layout instead of the "
                               "real nesting (debugging aid)"))
    parser.add_argument("--unfold-net-labels", type=str, default="outside",
                        choices=["outside", "inside", "none"],
                        metavar=_("MODE"),
                        help=_("--unfold: print the net name (NET 01, "
                               "NET 02, ...) inside every net; inside "
                               "mirrors the text so it reads correctly "
                               "when the folded model is viewed from the "
                               "inside (default: outside)"))
    parser.add_argument("--unfold-orient-marks", type=str, default="outside",
                        choices=["outside", "inside", "none"],
                        metavar=_("MODE"),
                        help=_("--unfold: add an orientation mark "
                               "(triangle plus the OUTSIDE word) to every "
                               "net so the printed side is known to face "
                               "outwards; inside mirrors the mark so it "
                               "reads correctly when the folded model is "
                               "viewed from the inside (default: "
                               "outside)"))
    parser.add_argument("--unfold-no-leader-lines", action="store_true",
                        help=_("--unfold: omit the leader lines that "
                               "connect numbers printed outside their "
                               "facet to their edge; by default the "
                               "lines are drawn"))
    parser.add_argument("--unfold-max-overlap", type=float, default=1.0,
                        metavar=_("PCT"),
                        help=_("--unfold: max allowed net self-overlap in "
                               "percent of the net area; fold edges are "
                               "converted to extra cuts until the nets "
                               "stay below it (default: 1.0; 0 disables "
                               "the extra cuts)"))
    parser.add_argument("--unfold-max-overlap-mm", type=float, default=0.0,
                        metavar=_("MM"),
                        help=_("--unfold: absolute cap for the net "
                               "self-overlap in mm^2; the effective "
                               "budget per net is the smaller of the "
                               "percentage and this cap, so huge nets "
                               "cannot hide a large uncuttable double "
                               "coverage (default: 0; every "
                               "self-crossing is separated into "
                               "distinct nets)"))
    parser.add_argument("--reduce-faces", type=float, default=None,
                        metavar=_("PCT"),
                        # no literal % here: argparse %-formats help
                        # strings, a bare percent would crash --help
                        help=_("Reduce the mesh to PCT percent of its "
                               "faces (low-poly conversion, e.g. 10 keeps "
                               "one tenth of the triangles) and write "
                               "INPUT-<pct>pct.stl; standalone, or before "
                               "--unfold to unfold the low-poly mesh; not "
                               "with --interlock or --reconstruct"))
    parser.add_argument("--reduce-to", type=int, default=None,
                        metavar=_("N"),
                        help=_("--reduce-to: reduce the mesh to at most "
                               "N faces (absolute count instead of the "
                               "--reduce-faces percentage; e.g. 300 for a "
                               "papercraft budget) and write "
                               "INPUT-<n>f.stl; standalone, or before "
                               "--unfold to unfold the low-poly mesh; not "
                               "with --interlock or --reconstruct; not "
                               "combinable with --reduce-faces"))
    parser.add_argument("--interlock-angle", type=float, default=90.0,
                        metavar=_("DEG"),
                        help=_("Azimuth angle between the two plate families "
                               "in degrees (default: 90 = classic cross)"))
    parser.add_argument("--interlock-tilt", type=str, default="0,0",
                        metavar=_("DEG,DEG"),
                        help=_("Tilt of each plate family out of the vertical, "
                               "e.g. '10,-15' (default: 0,0)"))
    parser.add_argument("--interlock-spacing", type=str, default="auto",
                        metavar=_("MM[,MM]|auto"),
                        help=_("Plane spacing per family in mm, e.g. '25' or "
                               "'20,30' (default: auto from the model size)"))
    parser.add_argument("--interlock-adaptive", nargs="?", const=1.0,
                        default=None, type=float, metavar=_("FACTOR"),
                        help=_("Adaptive plane spacing in auto mode: planes "
                               "follow the surface curvature; FACTOR 0..1 "
                               "blends towards the uniform grid (default "
                               "factor: 1)"))
    parser.add_argument("--interlock-joints", type=str, default="half",
                        choices=["half", "through"], metavar=_("half|through"),
                        help=_("Joint style at the plate crossings: 'half' "
                               "uses staggered half-depth slots so the "
                               "crossings are completely filled (default); "
                               "'through' cuts both plates through the full "
                               "depth, which leaves an empty column at each "
                               "crossing"))
    parser.add_argument("--cut-color", type=str, default="#FF0000", metavar=_("COLOR"),
                        help=_("Color of the cut contours (#RRGGBB or a name like "
                               "red/blue, default: red)"))
    parser.add_argument("--label-color", type=str, default="#0000FF", metavar=_("COLOR"),
                        help=_("Color of the labels (#RRGGBB or a name, default: blue)"))
    parser.add_argument("--workers", type=int, default=0, metavar=_("COUNT"),
                        help=_("Number of parallel worker processes for the "
                               "nesting optimization (default: 0 = automatic, "
                               "all cores minus 2)"))
    parser.add_argument("--lang", type=str, default="auto", choices=["auto", "en", "de"],
                        help=_("Language for messages (default: auto = environment)"))
    parser.add_argument("--version", action="version", version=_version_string(),
                        help=_("Show version and exact code state (git commit) and exit"))
    return parser


def _version_string() -> str:
    """Return the version plus the exact git state, e.g. '1.2.0 (git v1.2.0-2-g1a2b3c4)'"""
    try:
        proc = subprocess.run(
            ["git", "describe", "--tags", "--always", "--dirty"],
            capture_output=True, text=True, timeout=5,
            cwd=Path(__file__).resolve().parent)
    except (OSError, subprocess.SubprocessError):
        proc = None
    if proc is not None and proc.returncode == 0 and proc.stdout.strip():
        return f"{__version__} (git {proc.stdout.strip()})"
    return __version__


def _detect_lang(argv: list[str]) -> str:
    """Read --lang from argv before parsing so --help is already translated."""
    for i, arg in enumerate(argv):
        if arg == "--lang" and i + 1 < len(argv):
            return argv[i + 1]
        if arg.startswith("--lang="):
            return arg.split("=", 1)[1]
    return "auto"


def main(argv=None):
    argv = list(sys.argv[1:] if argv is None else argv)
    setup_i18n(_detect_lang(argv))
    args = build_parser().parse_args(argv)

    if args.layer and (args.interlock or args.unfold):
        raise SystemExit(
            _("--layer cannot be combined with --interlock or --unfold."))
    if args.interlock and args.unfold:
        raise SystemExit(
            _("--unfold cannot be combined with --interlock."))
    if args.reduce_faces is not None or args.reduce_to is not None:
        if args.reduce_faces is not None and args.reduce_to is not None:
            raise SystemExit(
                _("--reduce-to and --reduce-faces cannot be combined - "
                  "give exactly one target."))
        if args.interlock:
            raise SystemExit(
                _("--reduce-faces cannot be combined with --interlock."))
        if args.reconstruct:
            raise SystemExit(
                _("--reduce-faces cannot be combined with "
                  "--reconstruct."))
        if not args.input:
            raise SystemExit(_("--reduce-faces needs an input mesh."))
        if args.reduce_to is not None:
            if args.reduce_to < 4:
                raise SystemExit(
                    _("--reduce-to N must be at least 4 (a closed mesh "
                      "cannot have fewer faces)."))
        elif not 0 < args.reduce_faces <= 100:
            raise SystemExit(
                _("--reduce-faces PCT must be greater than 0 and at most "
                  "100."))
        # Imported lazily like the other mode modules; the reduced mesh
        # is written next to the input unless --model/--output-dir say
        # otherwise (slicer records that below for reduce.output_path).
        args._explicit_outdir = "--output-dir" in argv
        import reduce as reduce_module
        if args.unfold:
            # Reduce first, then unfold the low-poly mesh: the nets are
            # cut from the simplified model and the reduced model is
            # written alongside the sheets.
            args.input = str(reduce_module.reduce_to_file(args))
            import unfold
            unfold.run(args)
            return
        reduce_module.run(args)
        return
    if args.reconstruct:
        if args.interlock:
            raise SystemExit(
                _("--reconstruct cannot be combined with --interlock."))
        if args.unfold:
            raise SystemExit(
                _("--reconstruct cannot be combined with --unfold."))
        if args.input:
            raise SystemExit(
                _("Give either an input mesh or --reconstruct, not both."))
        if args.model:
            model_out = args.model
        elif "--output-dir" in argv:
            args.output_dir.mkdir(parents=True, exist_ok=True)
            model_out = args.output_dir / "reconstructed.stl"
        else:
            # next to the sheet files - that is where a reconstruction
            # belongs when the sheets live outside the default out dir
            model_out = args.reconstruct / "reconstructed.stl"
        meta = _read_sheet_meta(args.reconstruct)
        if (args.reconstruct / "unfold-meta.json").exists():
            # Unfold sheets carry their reconstruction metadata (fold
            # graph, facet frames, triangulation) in one JSON file next
            # to the sheets - delegate to the module that produced it.
            import unfold
            unfold.reconstruct_run(args, model_out,
                                   args.reconstruct / "unfold-meta.json")
            return
        if meta and meta.get("mode") == "interlock":
            # Interlock sheets carry their own reconstruction plan in the
            # per-part data-cs attributes / XDATA - delegate to the module
            # that produced them.
            import interlock
            interlock.reconstruct_run(args, model_out, meta)
            return
        # Plain stacked sheets (no interlock/unfold metadata) are
        # rebuilt by the layering module that produced them.
        import layer
        layer.reconstruct_run(args, model_out)
        return
    if args.interlock:
        # Imported lazily: the interlock module shares this file's
        # infrastructure, and importing it here (instead of at the top)
        # keeps the stacked-mode startup free of the extra module.
        import interlock
        interlock.run(args)
        return
    if args.unfold:
        # Imported lazily for the same reason as interlock above.
        import unfold
        unfold.run(args)
        return
    if not args.input:
        raise SystemExit(
            _("Please provide an input mesh (STL/OBJ/PLY) or --reconstruct DIR."))

    # Imported lazily like the other mode modules: the layering
    # module shares this file's infrastructure, and importing it
    # here (instead of at the top) keeps --reconstruct and the
    # other modes' startup free of the extra module.
    import layer
    layer.run(args)


if __name__ == "__main__":
    main()
