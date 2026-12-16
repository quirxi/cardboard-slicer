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

__version__ = "1.8.0"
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


def apply_kerf(parts: list[Part], kerf: float) -> list[Part]:
    """Grow every contour by kerf/2 so cut parts keep their nominal size."""
    if kerf <= 0:
        return parts
    out = []
    for part in parts:
        grown = part.polygon.buffer(kerf / 2.0, join_style=2)
        if isinstance(grown, Polygon) and not grown.is_empty:
            out.append(Part(part.layer, part.z, orient(grown, 1.0),
                            tag=part.tag))
        else:
            out.append(part)
    return out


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
            polys = [p for p, *_ in placed_by_sheet[idx]]
            ent = (sheet_version[idx], STRtree(polys) if polys else None, polys)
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
                minx, miny, _, maxy = poly.bounds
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
                tp = translate(poly, dx, dy)
                _, tree, tpolys = sheet_tree(idx)
                if tree is not None:
                    clear = True
                    for gi in tree.query(box(x0 - margin, y0 - margin,
                                             x1 + margin, y1 + margin)):
                        gp = tpolys[gi]
                        gx0, gy0, gx1, gy1 = gp.bounds
                        ddx = max(gx0 - x1, x0 - gx1, 0.0)
                        ddy = max(gy0 - y1, y0 - gy1, 0.0)
                        if math.hypot(ddx, ddy) >= margin - 1e-9:
                            continue
                        if gp.distance(tp) < margin - 1e-9:
                            clear = False
                            break
                    if not clear:
                        failed.add(ck)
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
            fits = [c for c in cands if top - c[2] >= margin - 1e-9]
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
                placed_by_sheet[src] = [
                    (translate(p.part.polygon, p.x, p.y),
                     *translate(p.part.polygon, p.x, p.y).bounds)
                    for p in src_sheet.parts]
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


def parse_layers(text: str) -> list[int]:
    """Parse a --layers value like '1,3,7-10' into a sorted layer list."""
    layers = set()
    for chunk in text.split(","):
        chunk = chunk.strip()
        if not chunk:
            continue
        if "-" in chunk:
            try:
                a_s, b_s = chunk.split("-", 1)
                a, b = int(a_s), int(b_s)
            except ValueError:
                raise SystemExit(
                    _("Invalid --layers '{v}' – expected comma-separated "
                      "layers or ranges like '1,3,7-10'").format(v=text))
            if a > b:
                a, b = b, a
            layers.update(range(a, b + 1))
        else:
            try:
                layers.add(int(chunk))
            except ValueError:
                raise SystemExit(
                    _("Invalid --layers '{v}' – expected comma-separated "
                      "layers or ranges like '1,3,7-10'").format(v=text))
    if not layers:
        raise SystemExit(
            _("Invalid --layers '{v}' – expected comma-separated "
              "layers or ranges like '1,3,7-10'").format(v=text))
    return sorted(layers)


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


def _find_holes(poly: Polygon, hole_d: float) -> list[Point]:
    """Centres of interior rings that match the dowel hole diameter
    (within a 0.75 mm tolerance for kerf and rounding)."""
    out = []
    for ring in poly.interiors:
        r = Polygon(ring)
        if r.is_empty or r.area <= 0:
            continue
        d_eq = 2.0 * math.sqrt(r.area / math.pi)
        if abs(d_eq - hole_d) <= 0.75:
            out.append(r.centroid)
    return out


def _iou(cand: Polygon, ref: Polygon) -> float:
    """Intersection-over-union of two polygons (0.0 on invalid geometry)."""
    try:
        inter = cand.intersection(ref).area
        union = cand.area + ref.area - inter
        return inter / union if union > 0 else 0.0
    except Exception:
        return 0.0


def _pair_angle(p1: Point, p2: Point) -> float:
    """Direction of the vector p1 -> p2, folded into [0, 180) so a hole
    pair (a, b) and (b, a) give the same value."""
    return math.degrees(math.atan2(p2.y - p1.y, p2.x - p1.x)) % 180.0


def _fold_angle(delta: float) -> float:
    """Fold an angle difference into (-180, 180]."""
    return (delta + 180.0) % 360.0 - 180.0


def _restore_orientation(
        entries: list[tuple[int, float | None, Polygon, Point | None, bool]],
        hole_d: float) -> tuple[list[Polygon], int, int]:
    """Undo the sheet nesting as far as the sheets allow.

    Layers with two or more dowel holes are restored exactly: a hole pair
    whose distance matches a hole pair of the previous layer fixes rotation
    (folded into [0, 180) so the pair order does not matter) and translation.
    Transition layers carry both hole sets and bridge the segments this way.

    The folded pair angle leaves a 180 degree ambiguity. The label anchor
    (the parsed text position - labels are always engraved at the top of
    the contour in the model frame) is an exact oracle for it: the branch
    whose anchor points "up" from the contour centroid wins. Only when the
    anchor is missing or undecisive (label close to the centroid level,
    e.g. crescent shapes) does the contour overlap against the last few
    placed layers decide, with the centroid-direction jump as tie-break.

    Mirrored layers (top layer cut flipped in --top-label underside mode,
    marked with " u") additionally get reflection candidates: the part was
    mirrored across its dowel-hole line, so reflecting the aligned
    candidates back across the (normalized) pair line un-mirrors them; the
    anchor oracle picks the correct branch.

    Layers without a matching hole pair are aligned approximately: rotation
    chosen by best overlap with the previous layer (15 degree steps) and
    translation by centroid (mirrored layers also try the reflected
    variants). Returns (polys, exact_count, approx_count)."""
    polys: list[Polygon] = []
    exact = approx = 0
    prev_poly: Polygon | None = None
    prev_holes: list[Point] | None = None
    memory: list[Polygon] = []  # last few placed layers for branch scoring
    k_mem = 5

    def _centroid_angle(cand: Polygon, mid: Point | None) -> float | None:
        if mid is None:
            return None
        c = cand.centroid
        if c.distance(mid) < 1e-6:
            return None
        return math.degrees(math.atan2(c.y - mid.y, c.x - mid.x))

    def _anchor_sine(cand: Polygon, anchor: Point | None) -> float | None:
        """Sine of the centroid -> label anchor direction. In the model
        frame the label sits at the top of the contour, so the correct
        branch has a clearly positive sine while the 180 degree branch has
        the exact opposite."""
        if anchor is None:
            return None
        c = cand.centroid
        dx, dy = anchor.x - c.x, anchor.y - c.y
        d = math.hypot(dx, dy)
        return dy / d if d > 1e-9 else None

    def _variants(cand: Polygon, anchor: Point | None, target: Point,
                  is_mirrored: bool) -> list[tuple[Polygon, Point | None,
                                                   Point]]:
        """The 180 degree pair ambiguity as candidate variants; mirrored
        layers also try the reflection across the horizontal line through
        `target` (the normalized dowel-pair line), which un-mirrors the
        cut-mirrored part. Returns (poly, anchor, target) triples."""
        out = [(cand, anchor, target)]
        r180 = rotate(cand, 180.0, origin=target)
        a180 = (rotate(anchor, 180.0, origin=target)
                if anchor is not None else None)
        out.append((r180, a180, target))
        if is_mirrored:
            m = (1.0, 0.0, 0.0, -1.0, 0.0, 2.0 * target.y)
            refl = affine_transform(cand, m)
            refla = affine_transform(anchor, m) if anchor is not None else None
            out.append((refl, refla, target))
            out.append((affine_transform(r180, m),
                        affine_transform(a180, m) if a180 is not None
                        else None, target))
        return out

    def _choose(candidates: list, refs: list[Polygon] | None) -> Polygon:
        """Pick the best candidate: label-anchor oracle first (exact 180
        degree decision), then contour overlap against the reference
        layers, then the centroid-direction jump tie-break."""
        pool = candidates
        anchored = [k for k, (_c, a, _t) in enumerate(pool) if a is not None]
        if anchored:
            # _anchor_sine is None when the anchor sits on the centroid
            sines = [s for s in ((_anchor_sine(pool[k][0], pool[k][1]), k)
                                 for k in anchored) if s[0] is not None]
            if sines:
                best_s = max(s for s, _k in sines)
                if best_s > 0.05:
                    up = [k for s, k in sines if s >= best_s - 0.02]
                    if len(up) == 1:
                        return pool[up[0]][0]
                    pool = [pool[k] for k in sorted(up)]
        if refs:
            scores = [sum(_iou(cand, r) for r in refs)
                      for cand, _a, _t in pool]
            best = max(scores)
            pool = [c for c, s in zip(pool, scores) if s >= best - 1e-6 * len(refs)]
        if len(pool) == 1:
            return pool[0][0]

        def _jump(cand_mid):
            cand, _a, mid = cand_mid
            cur = _centroid_angle(cand, mid)
            ref = _centroid_angle(prev_poly, mid)
            if cur is None or ref is None:
                return None
            return abs(_fold_angle(cur - ref))

        jumps = [(_jump(cm), cm) for cm in pool]
        defined = [j for j in jumps if j[0] is not None]
        return (min(defined, key=lambda t: t[0])[1][0]
                if defined else pool[0][0])

    def _choose_stepwise(step_variants: list, refs: list[Polygon]) -> Polygon:
        """Pick the rotation step by contour overlap against the placed
        layers, then resolve the within-step variants (180 degree / mirror
        branches) with the normal _choose hierarchy.

        The anchor oracle must NOT pre-filter the 15 degree scan: a hole-less
        layer has to follow the frame of the already placed layers, which is
        defined by the dowel-pair alignment (pair line horizontal), not by
        the label-up convention. Pre-filtering by the anchor would lock the
        scan to label-up-ish steps and pick a wrong rotation whenever the
        pair line is not horizontal in the model frame (e.g. a square with
        the holes on its diagonal).
        """
        best_variants = None
        best_score = None
        for variants in step_variants:
            score = max(sum(_iou(cand, r) for r in refs)
                        for cand, _a, _t in variants)
            if best_score is None or score > best_score + 1e-9:
                best_variants, best_score = variants, score
        return _choose(best_variants, refs)

    for _layer, _z, poly, anchor, is_mirrored in entries:
        holes = _find_holes(poly, hole_d)
        if len(holes) >= 2:
            pairs = sorted(
                ((holes[i].distance(holes[j]), i, j)
                 for i in range(len(holes)) for j in range(i + 1, len(holes))),
                key=lambda t: -t[0])
            candidates = []
            if prev_holes:
                # All previous pairs per distance - a transition layer carries
                # two hole sets that can share the same pair distance, so the
                # distance match alone is ambiguous and IoU decides below.
                prev_pairs: dict[int, list[tuple[int, int]]] = {}
                for i in range(len(prev_holes)):
                    for j in range(i + 1, len(prev_holes)):
                        d = round(prev_holes[i].distance(prev_holes[j]), 1)
                        prev_pairs.setdefault(d, []).append((i, j))
                for d, i, j in pairs:
                    for m in prev_pairs.get(round(d, 1), ()):
                        a, b = prev_holes[m[0]], prev_holes[m[1]]
                        ang = (_pair_angle(a, b)
                               - _pair_angle(holes[i], holes[j]))
                        mid = Point((holes[i].x + holes[j].x) / 2.0,
                                    (holes[i].y + holes[j].y) / 2.0)
                        cand = rotate(poly, ang, origin=mid)
                        cand = translate(cand,
                                         xoff=(a.x + b.x) / 2.0 - mid.x,
                                         yoff=(a.y + b.y) / 2.0 - mid.y)
                        anch = None
                        if anchor is not None:
                            anch = rotate(Point(anchor.x, anchor.y), ang,
                                          origin=mid)
                            anch = translate(anch,
                                             xoff=(a.x + b.x) / 2.0 - mid.x,
                                             yoff=(a.y + b.y) / 2.0 - mid.y)
                        # The folded pair angle cannot distinguish the true
                        # orientation from the one rotated by 180 degrees -
                        # both variants are candidates (mirrored layers also
                        # get their reflections) and the anchor oracle (with
                        # the overlap tie-breaks) decides.
                        target = Point((a.x + b.x) / 2.0, (a.y + b.y) / 2.0)
                        candidates.extend(_variants(cand, anch, target,
                                                    is_mirrored))
            if candidates:
                refs = memory[-k_mem:] if memory else (
                    [prev_poly] if prev_poly is not None else None)
                poly = _choose(candidates, refs)
            else:
                # First hole pair of the stack: define the reference frame
                # (pair direction horizontal, pair midpoint at the origin).
                d, i, j = pairs[0]
                ang = -_pair_angle(holes[i], holes[j])
                mid = Point((holes[i].x + holes[j].x) / 2.0,
                            (holes[i].y + holes[j].y) / 2.0)
                cand = rotate(poly, ang, origin=mid)
                cand = translate(cand, xoff=-mid.x, yoff=-mid.y)
                anch = None
                if anchor is not None:
                    anch = rotate(Point(anchor.x, anchor.y), ang, origin=mid)
                    anch = translate(anch, xoff=-mid.x, yoff=-mid.y)
                origin = Point(0.0, 0.0)
                poly = _choose(_variants(cand, anch, origin, is_mirrored),
                               None)
            exact += 1
        else:
            c = poly.centroid
            if prev_poly is None:
                cand = translate(poly, xoff=-c.x, yoff=-c.y)
                anch = (translate(anchor, xoff=-c.x, yoff=-c.y)
                        if anchor is not None else None)
                poly = _choose(_variants(cand, anch, Point(0.0, 0.0),
                                         is_mirrored), None)
            else:
                pc = prev_poly.centroid
                step_variants = []
                for step in range(0, 360, 15):
                    cand = translate(rotate(poly, step, origin=c),
                                     xoff=pc.x - c.x, yoff=pc.y - c.y)
                    anch = None
                    if anchor is not None:
                        anch = translate(rotate(Point(anchor.x, anchor.y),
                                                step, origin=c),
                                         xoff=pc.x - c.x, yoff=pc.y - c.y)
                    step_variants.append(_variants(cand, anch, pc,
                                                   is_mirrored))
                refs = memory[-k_mem:] if memory else [prev_poly]
                poly = _choose_stepwise(step_variants, refs)
            approx += 1
        if not poly.is_valid:
            poly = poly.buffer(0)
        polys.append(poly)
        prev_poly = poly
        prev_holes = _find_holes(poly, hole_d)
        memory.append(poly)

    # The bottom layer is not drilled (the dowels start in blind holes one
    # layer above the bottom face), so it was only centroid-centred in its
    # arbitrary sheet rotation. Re-align it to the first drilled layer by
    # contour overlap, like any other hole-less layer.
    if (entries and len(polys) >= 2
            and len(_find_holes(entries[0][2], hole_d)) < 2):
        raw0, anchor0, mir0 = entries[0][2], entries[0][3], entries[0][4]
        c0 = raw0.centroid
        target = polys[1].centroid
        step_variants = []
        for step in range(0, 360, 15):
            cand = translate(rotate(raw0, step, origin=c0),
                             xoff=target.x - c0.x, yoff=target.y - c0.y)
            anch = None
            if anchor0 is not None:
                anch = translate(rotate(Point(anchor0.x, anchor0.y), step,
                                        origin=c0),
                                 xoff=target.x - c0.x, yoff=target.y - c0.y)
            step_variants.append(_variants(cand, anch, target, mir0))
        refs = memory[1:1 + k_mem] if len(memory) > 1 else None
        if refs:
            polys[0] = _choose_stepwise(step_variants, refs)
        else:
            polys[0] = _choose(
                [v for variants in step_variants for v in variants], refs)
    return polys, exact, approx


def _ring_moments(coords) -> tuple[float, float, float, float, float, float]:
    """Area moments (A, Sx, Sy, Sxx, Syy, Sxy) of one closed ring via the
    shoelace-style integrals (Green's theorem)."""
    pts = list(coords)
    if pts[0] == pts[-1]:
        pts = pts[:-1]
    A = Sx = Sy = Sxx = Syy = Sxy = 0.0
    n = len(pts)
    for i in range(n):
        x1, y1 = pts[i]
        x2, y2 = pts[(i + 1) % n]
        cross = x1 * y2 - x2 * y1
        A += cross
        Sx += (x1 + x2) * cross
        Sy += (y1 + y2) * cross
        Sxx += (x1 * x1 + x1 * x2 + x2 * x2) * cross
        Syy += (y1 * y1 + y1 * y2 + y2 * y2) * cross
        Sxy += (2 * x1 * y1 + x1 * y2 + x2 * y1 + 2 * x2 * y2) * cross
    return (A / 2.0, Sx / 6.0, Sy / 6.0,
            Sxx / 12.0, Syy / 12.0, Sxy / 24.0)


def _principal_axis_angle(polys: list[Polygon]) -> float:
    """Angle (degrees, counter-clockwise from +x) of the footprint's principal
    area axis. Unlike the minimum bounding box, this yields a natural-looking
    orientation for shapes like teardrops, whose minimum-area box is diagonal."""
    A = Sx = Sy = Sxx = Syy = Sxy = 0.0
    for p in polys:
        for g in getattr(p, "geoms", [p]):
            if not isinstance(g, Polygon) or g.is_empty:
                continue
            parts = [(g.exterior, 1.0)]
            parts += [(r, -1.0) for r in g.interiors]
            for ring, sign in parts:
                m = _ring_moments(ring.coords)
                A += sign * m[0]
                Sx += sign * m[1]
                Sy += sign * m[2]
                Sxx += sign * m[3]
                Syy += sign * m[4]
                Sxy += sign * m[5]
    if A <= 1e-12:
        return 0.0
    cx, cy = Sx / A, Sy / A
    sxx = Sxx / A - cx * cx
    syy = Syy / A - cy * cy
    sxy = Sxy / A - cx * cy
    return 0.5 * math.degrees(math.atan2(2.0 * sxy, sxx - syy))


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


def reconstruct_from_sheets(svg_dir: Path, thickness: float | None,
                            model_out: Path, hole_diameter: float):
    """Read every *.svg (or *.dxf) sheet in `svg_dir` (sheet or single-part
    export), stack the labelled parts at their labelled heights and write the
    reconstructed model to `model_out` (format chosen by the file extension).
    Without `thickness`, it is derived from the label z heights."""
    _check_triangulation_engine()
    svgs = sorted(svg_dir.glob("*.svg"))
    dxfs = sorted(svg_dir.glob("*.dxf"))
    if svgs:
        paths = svgs
        parse = parse_sheet_svg
        if dxfs:
            print(_("Note: {n} DXF file(s) ignored \u2013 the SVG files are used.")
                  .format(n=len(dxfs)), file=sys.stderr)
    elif dxfs:
        paths = dxfs
        parse = parse_sheet_dxf
    else:
        raise SystemExit(
            _("No SVG or DXF files found in {d}.").format(d=svg_dir))
    entries: list[tuple[int, float | None, Polygon, Point | None, bool]] = []
    unlabelled = 0
    kerf = _sheet_kerf(paths)
    for p in paths:
        for poly, label, anchor, _data in parse(p):
            m = _LABEL_RE.match(label) if label else None
            if m is None:
                unlabelled += 1
                continue
            z = float(m.group(2)) if m.group(2) is not None else None
            mirrored = label.strip().endswith(" u")
            entries.append((int(m.group(1)), z, poly, anchor, mirrored))
    if not entries:
        raise SystemExit(
            _("No labelled parts found in {d} \u2013 run the slicer with "
              "labels enabled (default) so every part can be assigned to "
              "its layer.").format(d=svg_dir))
    entries.sort(key=lambda e: e[0])
    dup = sorted(l for l, c in Counter(e[0] for e in entries).items() if c > 1)
    if dup:
        raise SystemExit(
            _("Layer(s) {l} appear more than once in the SVG files \u2013 "
              "cannot stack them.").format(l=", ".join(map(str, dup))))
    if thickness is None:
        zs = sorted({round(z, 3) for _l, z, _p, _a, _m in entries
                     if z is not None})
        diffs = [b - a for a, b in zip(zs, zs[1:])]
        if not diffs:
            raise SystemExit(
                _("Cannot derive the cardboard thickness from the labels \u2013 "
                  "pass --thickness explicitly."))
        thickness = float(np.median(diffs))
        print(_("Derived cardboard thickness {t:.2f} mm from the label heights.")
              .format(t=thickness))
    if thickness <= 0:
        raise SystemExit(_("--thickness must be greater than 0."))
    polys, exact, approx = _restore_orientation(entries, hole_diameter)
    n_mirrored = sum(1 for e in entries if e[4])
    if n_mirrored:
        print(
            _("Note: {n} mirrored top layer(s) (label ending in ' u') were "
              "un-mirrored.").format(n=n_mirrored),
            file=sys.stderr,
        )
    if exact == 0:
        print(
            _("No registration holes found \u2013 layer rotation is approximated "
              "from neighbouring layers. Export with --holes for an exactly "
              "aligned reconstruction."),
            file=sys.stderr,
        )
    elif approx:
        print(
            _("Note: {n} layer(s) without a matching hole pair were aligned "
              "approximately.").format(n=approx),
            file=sys.stderr,
        )
    pieces = []
    skipped = 0
    for (layer, z, _p, _a, _m), poly in zip(entries, polys):
        z_mid = z if z is not None else (layer - 0.5) * thickness
        try:
            part_mesh = trimesh.creation.extrude_polygon(poly, height=thickness)
        except Exception as exc:
            print(
                _("WARNING: could not extrude layer {l}: {e}").format(
                    l=layer, e=exc),
                file=sys.stderr,
            )
            skipped += 1
            continue
        part_mesh.apply_translation([0, 0, z_mid - thickness / 2.0])
        pieces.append(part_mesh)
    if not pieces:
        raise SystemExit(_("No layer could be extruded."))
    ext = model_out.suffix.lower()
    if ext not in (".stl", ".obj", ".ply"):
        raise SystemExit(
            _("Unsupported model format '{e}' \u2013 use stl, obj or ply.").format(
                e=ext or model_out.name))
    model_out.parent.mkdir(parents=True, exist_ok=True)
    mesh = trimesh.util.concatenate(pieces)
    # Canonical in-plane orientation: the absolute orientation is set by the
    # first layer's nesting rotation and is arbitrary – rotate the whole
    # stack so the footprint's principal (longest) area axis lies horizontal.
    # This makes the result directly comparable with the original model; the
    # previous minimum-bounding-box rule tilted e.g. teardrop shapes
    # diagonally, because their diagonal bounding box has the least area.
    deg = -_principal_axis_angle(polys)
    a = np.radians(deg)
    mesh.apply_transform(np.array([
        [np.cos(a), -np.sin(a), 0.0, 0.0],
        [np.sin(a), np.cos(a), 0.0, 0.0],
        [0.0, 0.0, 1.0, 0.0],
        [0.0, 0.0, 0.0, 1.0]]))
    mesh.export(model_out)
    layers = [e[0] for e in entries]
    missing = [l for l in range(min(layers), max(layers) + 1)
               if l not in set(layers)]
    print(_("Reconstructed {n} layers from {f} file(s).").format(
        n=len(pieces), f=len(paths)))
    if missing:
        print(
            _("Missing layers: {l}.").format(l=", ".join(map(str, missing))),
            file=sys.stderr,
        )
    if unlabelled:
        print(
            _("Note: {n} part(s) had no readable label and were skipped.").format(
                n=unlabelled),
            file=sys.stderr,
        )
    if skipped:
        print(
            _("Note: {n} layer(s) could not be extruded and were skipped.").format(
                n=skipped),
            file=sys.stderr,
        )
    print(_("Model: {w:.1f} x {d:.1f} x {h:.1f} mm written to {f}").format(
        w=mesh.bounds[1][0] - mesh.bounds[0][0],
        d=mesh.bounds[1][1] - mesh.bounds[0][1],
        h=mesh.bounds[1][2] - mesh.bounds[0][2],
        f=model_out))
    if kerf > 0:
        print(
            _("Note: the contours are kerf-compensated \u2013 generate with "
              "--kerf 0 for a 1:1 comparison with the original mesh."),
            file=sys.stderr,
        )


def parse_hole_positions(text: str) -> list[tuple[float, float]]:
    """Parse a manual --hole-position value: 'x,y' or 'x1,y1;x2,y2'."""
    positions = []
    for chunk in text.split(";"):
        try:
            x_s, y_s = [p.strip() for p in chunk.split(",")]
            positions.append((float(x_s), float(y_s)))
        except ValueError:
            raise SystemExit(
                _("Invalid --hole-position '{v}' – expected 'x,y' or 'x1,y1;x2,y2'")
                .format(v=text))
    if not 1 <= len(positions) <= 2:
        raise SystemExit(
            _("Invalid --hole-position '{v}' – expected 'x,y' or 'x1,y1;x2,y2'")
            .format(v=text))
    return positions


def _lead_bits(mask: int) -> int:
    """Number of consecutive set bits starting at bit 0."""
    n = 0
    while mask & 1:
        n += 1
        mask >>= 1
    return n


def _is_circular(polygon: Polygon, tol: float = 0.02) -> bool:
    """True when the outer contour is a circle, i.e. the layer is
    rotationally symmetric."""
    ext = polygon.exterior
    length = ext.length
    if length <= 0:
        return False
    c = polygon.centroid
    rmin, rmax = math.inf, 0.0
    for i in range(72):
        pt = ext.interpolate(length * i / 72.0)
        rr = math.hypot(pt.x - c.x, pt.y - c.y)
        rmin = min(rmin, rr)
        rmax = max(rmax, rr)
    return rmax > 0 and (rmax - rmin) / rmax <= tol


def _best_hole_positions(sub: list[Part], rad: float, min_d: float,
                         count: int,
                         forbid: list[tuple[float, float, float]] | None = None,
                         covers: dict | None = None
                         ) -> tuple[list[tuple[float, float]] | None, int]:
    """Grid search for hole positions carried by the longest contiguous run
    of layers starting at the first (bottom-most) layer of `sub`.

    A layer carries the positions when its contour, eroded by the clearance
    zone, contains all hole centres. The first layer of `sub` is a segment
    start: its holes must additionally rest on the material of the layer
    below (cover of the layer below that), or the dowel bottom would be
    exposed in that layer's overhang ring and visible from underneath.
    `forbid` lists (x, y, dist) keep-outs used on transition layers, so a
    new hole set never touches the holes of the segment below. Returns
    (positions, number of leading layers) or (None, 0). Ties keep the
    largest centre distance; a single hole is placed as far away from the
    keep-outs as possible (diametrically opposite on rotationally
    symmetric bodies)."""
    eros = []
    for i, p in enumerate(sub):
        base = p.polygon
        if covers is not None:
            cov = covers.get(p.layer)
            if cov is not None:
                base = base.intersection(cov)
            if i == 0:
                below = covers.get(p.layer - 2)
                if below is not None:
                    base = base.intersection(below)
        eros.append(base.buffer(-rad, resolution=16))
    minx = min(p.polygon.bounds[0] for p in sub)
    maxx = max(p.polygon.bounds[2] for p in sub)
    miny = min(p.polygon.bounds[1] for p in sub)
    maxy = max(p.polygon.bounds[3] for p in sub)
    span = max(maxx - minx, maxy - miny, 1.0)
    step = max(2.5, math.sqrt(span * span / 8000.0))
    xs = np.arange(minx + rad, maxx - rad + step, step)
    ys = np.arange(miny + rad, maxy - rad + step, step)
    grid_x, grid_y = np.meshgrid(xs, ys)
    xf, yf = grid_x.ravel(), grid_y.ravel()
    masks = [0] * xf.size
    bit = 1
    for e in eros:
        if not e.is_empty:
            for j in np.nonzero(shapely.contains_xy(e, xf, yf))[0]:
                masks[j] |= bit
        bit <<= 1
    if forbid:
        ok = np.ones(xf.shape, dtype=bool)
        for fx, fy, fd in forbid:
            ok &= (xf - fx) ** 2 + (yf - fy) ** 2 >= fd * fd
        for j in np.nonzero(~ok)[0]:
            masks[j] = 0
    if count == 1:
        best_j, best_lead, best_d, best_bc = -1, 0, -1.0, -1
        for j, m in enumerate(masks):
            if not m:
                continue
            lead = _lead_bits(m)
            d = 0.0
            if forbid:
                d = min((xf[j] - fx) ** 2 + (yf[j] - fy) ** 2
                        for fx, fy, fd in forbid)
            bc = m.bit_count()
            if lead > best_lead or (lead == best_lead
                                    and (d > best_d
                                         or (d == best_d and bc > best_bc))):
                best_j, best_lead, best_d, best_bc = j, lead, d, bc
        if best_j < 0:
            return None, 0
        pos = (float(xf[best_j]), float(yf[best_j]))
        if forbid:
            pos = _refine_hole_pos(np.array(eros[:best_lead], dtype=object),
                                   pos, forbid, step)
        return [pos], best_lead
    order = sorted(range(len(masks)), key=lambda j: masks[j].bit_count(),
                   reverse=True)
    best = None  # (leading layers, distance^2, index a, index b)
    for ii, a in enumerate(order):
        if best is not None and masks[a].bit_count() < best[0]:
            break
        ax, ay = xf[a], yf[a]
        for b in order[ii + 1:]:
            if best is not None and masks[b].bit_count() < best[0]:
                break
            dx = xf[b] - ax
            dy = yf[b] - ay
            d2 = dx * dx + dy * dy
            if d2 < min_d * min_d:
                continue
            lead = _lead_bits(masks[a] & masks[b])
            if best is None or lead > best[0] or (lead == best[0] and d2 > best[1]):
                best = (lead, d2, a, b)
    if best is None:
        return None, 0
    lead, _, a, b = best
    pa, pb = _refine_hole_pair(
        np.array(eros[:lead], dtype=object), (float(xf[a]), float(yf[a])),
        (float(xf[b]), float(yf[b])), min_d, forbid, step)
    return [pa, pb], lead


def _refine_hole_pair(eros: list, pa: tuple[float, float],
                      pb: tuple[float, float], min_d: float,
                      forbid: list[tuple[float, float, float]] | None,
                      step: float
                      ) -> tuple[tuple[float, float], tuple[float, float]]:
    """Local hill-climbing refinement of a hole pair after the grid search.

    The grid quantizes candidate positions, so the returned pair is only
    maximal on the grid. This moves each centre by decreasing steps in 8
    directions to push the centres further apart while both stay inside
    every eroded contour in `eros` (the layers carrying the pair) and
    respect `min_d` and the `forbid` keep-outs. The leading-layer count of
    the pair is never reduced, only its distance grows."""
    if eros.size == 0:
        return pa, pb

    def allowed(x: float, y: float) -> bool:
        if not shapely.contains_xy(eros, x, y).all():
            return False
        if forbid:
            return all((x - fx) ** 2 + (y - fy) ** 2 >= fd * fd
                       for fx, fy, fd in forbid)
        return True

    pts = [[pa[0], pa[1]], [pb[0], pb[1]]]
    while step >= 0.1:
        improved = False
        for i in (0, 1):
            other = pts[1 - i]
            best_d2 = (pts[i][0] - other[0]) ** 2 + (pts[i][1] - other[1]) ** 2
            best_mv = (0.0, 0.0)
            for ang in range(0, 360, 45):
                rad = math.radians(ang)
                nx = pts[i][0] + math.cos(rad) * step
                ny = pts[i][1] + math.sin(rad) * step
                if not allowed(nx, ny):
                    continue
                d2 = (nx - other[0]) ** 2 + (ny - other[1]) ** 2
                if d2 > best_d2 and d2 >= min_d * min_d:
                    best_d2 = d2
                    best_mv = (math.cos(rad) * step, math.sin(rad) * step)
            if best_mv != (0.0, 0.0):
                pts[i][0] += best_mv[0]
                pts[i][1] += best_mv[1]
                improved = True
        if not improved:
            step /= 2.0
    return (pts[0][0], pts[0][1]), (pts[1][0], pts[1][1])


def _refine_hole_pos(eros: list, pt: tuple[float, float],
                     forbid: list[tuple[float, float, float]],
                     step: float) -> tuple[float, float]:
    """Local hill-climbing refinement of a single hole centre.

    The grid quantizes candidate positions, so the selected centre is only
    far from the keep-outs on the grid. This moves the centre by decreasing
    steps in 8 directions to maximize the distance to the nearest keep-out
    (the holes of the segment below) while it stays inside every eroded
    contour in `eros` (the layers carrying the hole). The leading-layer
    count of the hole is never reduced, only its distance grows."""
    if eros.size == 0:
        return pt

    def allowed(x: float, y: float) -> bool:
        if not shapely.contains_xy(eros, x, y).all():
            return False
        return all((x - fx) ** 2 + (y - fy) ** 2 >= fd * fd
                   for fx, fy, fd in forbid)

    def score(x: float, y: float) -> float:
        return min((x - fx) ** 2 + (y - fy) ** 2 for fx, fy, fd in forbid)

    x, y = pt
    best = score(x, y)
    while step >= 0.1:
        improved = False
        for ang in range(0, 360, 45):
            rad = math.radians(ang)
            nx = x + math.cos(rad) * step
            ny = y + math.sin(rad) * step
            if allowed(nx, ny) and score(nx, ny) > best:
                x, y, best = nx, ny, score(nx, ny)
                improved = True
        if not improved:
            step /= 2.0
    return (x, y)


def _cover_map(parts: list[Part], top_mode: str) -> dict:
    """Material that hides each layer's top face after assembly:
    cover[n] = contour(n) \u2229 contour(n+1). The top layer is covered by
    the layer below in underside mode (its label sits on the flipped
    underside, and its dowel holes must stay inside that contact area too)
    and unrestricted otherwise. Returns {layer: Polygon | None}."""
    by_layer: dict[int, list] = {}
    for p in parts:
        by_layer.setdefault(p.layer, []).append(p.polygon)
    layers = sorted(by_layer)
    out: dict = {}
    for i, n in enumerate(layers):
        if i + 1 < len(layers):
            out[n] = unary_union(by_layer[layers[i + 1]])
        else:
            out[n] = (unary_union(by_layer[layers[-2]])
                      if top_mode == "underside" and len(layers) >= 2
                      else None)
    return out


def _mirror_across_line(geom, p1: Point, p2: Point):
    """Reflect a geometry across the line through p1 and p2."""
    ang = math.degrees(math.atan2(p2.y - p1.y, p2.x - p1.x))
    g = translate(geom, xoff=-p1.x, yoff=-p1.y)
    g = rotate(g, -ang, origin=(0.0, 0.0))
    g = affine_transform(g, (-1.0, 0.0, 0.0, 1.0, 0.0, 0.0))
    g = rotate(g, ang, origin=(0.0, 0.0))
    return translate(g, xoff=p1.x, yoff=p1.y)


def _mirror_line(parts_top: list[Part], hole_d: float) -> tuple[Point, Point]:
    """Mirror line for the flipped top layer: through the two dowel holes
    (largest pair) so the dowels still line up when the part is glued
    label-down; with one hole through that hole; otherwise through the
    vertical centre line of the part."""
    centers = [c for p in parts_top for c in _find_holes(p.polygon, hole_d)]
    if len(centers) >= 2:
        best = max(
            ((centers[i], centers[j])
             for i in range(len(centers)) for j in range(i + 1, len(centers))),
            key=lambda t: t[0].distance(t[1]))
        return best[0], best[1]
    if len(centers) == 1:
        return centers[0], Point(centers[0].x, centers[0].y + 1.0)
    minx, miny, maxx, maxy = unary_union(
        [p.polygon for p in parts_top]).bounds
    cx = (minx + maxx) / 2.0
    return Point(cx, miny), Point(cx, maxy)


def plan_hole_segments(parts: list[Part], diameter: float,
                       covers: dict | None = None
                       ) -> list[tuple[int, int, list[tuple[float, float]]]]:
    """Plan registration holes bottom-up as one or more segments.

    Each segment is a set of 1 hole (rotationally symmetric bodies) or 2
    holes (as far apart as possible) carried by a contiguous run of layers;
    a dowel only works when every layer between its bottom and top layer
    carries it. The first layer of every following segment is the last
    drilled layer of the previous one (the transition layer carries both
    hole sets, anchoring the new dowels in the lower stack).

    A solid rotationally symmetric body gets a single-hole plan: a centric
    dowel keeps the tilt lever arm minimal and rotation does not matter for
    a circular cross section. A hollow rotationally symmetric body always
    gets two holes – its dowel necessarily sits off-centre in the material
    ring, and a single dowel lets the layer tilt out of the stacking plane.
    Layers that no segment covers stay un-drilled. When `covers` is given,
    hole positions are additionally restricted to the area covered by the
    neighbouring layer, so the dowel ends stay hidden in the glued model.
    The outer layers are never drilled: the dowels of the first and last
    segment end one layer inside the visible bottom/top faces, in blind
    holes backed by the outer layer's material - the bottom and top
    layers themselves are aligned by their contour (and label) during
    assembly. Every segment start additionally rests on the material of
    the layer below, so no dowel bottom is exposed in an overhang ring
    and no dowel end is visible anywhere on the glued model.
    Returns a list of (first_layer, last_layer, positions)."""
    if diameter <= 0 or not parts:
        return []
    r = diameter / 2.0
    rad = r + 3.0
    keep_out = diameter + 3.0
    top_layer = parts[-1].layer

    def build(count: int) -> list[tuple[int, int, list[tuple[float, float]]]]:
        segments: list[tuple[int, int, list[tuple[float, float]]]] = []
        idx = 0
        while idx < len(parts):
            forbid = None
            if segments:
                forbid = [(x, y, keep_out)
                          for x, y in segments[-1][2]]
            positions, lead = _best_hole_positions(
                parts[idx:], rad, 3.0 * diameter, count, forbid, covers)
            if positions is None or lead == 0:
                break
            l_start = parts[idx].layer
            l_end = parts[min(idx + lead, len(parts)) - 1].layer
            segments.append((l_start, l_end, positions))
            if lead < 2 or l_end >= top_layer:
                break
            idx = idx + lead - 1
        return segments

    bottom_layer = parts[0].layer

    def sink_top_end(plan: list[tuple[int, int,
                                       list[tuple[float, float]]]]
                     ) -> list[tuple[int, int, list[tuple[float, float]]]]:
        """Trim the top layer off the last segment so the dowel ends sit
        in blind holes one layer below the visible top face instead of
        emerging on it."""
        while plan and plan[-1][1] >= top_layer:
            l0, l1, pos = plan[-1]
            if l1 - 1 >= l0:
                plan[-1] = (l0, l1 - 1, pos)
                break
            plan.pop()
        return plan

    def sink_bottom_start(plan: list[tuple[int, int,
                                           list[tuple[float, float]]]]
                          ) -> list[tuple[int, int,
                                          list[tuple[float, float]]]]:
        """Trim the bottom layer off the first segment so the dowel ends
        sit in blind holes one layer above the visible bottom face
        instead of emerging on it."""
        while plan and plan[0][0] <= bottom_layer:
            l0, l1, pos = plan[0]
            if l1 - 1 >= l0:
                plan[0] = (l0 + 1, l1, pos)
                break
            plan.pop(0)
        return plan

    if (all(_is_circular(p.polygon) for p in parts)
            and all(not p.polygon.interiors for p in parts)):
        plan1 = sink_bottom_start(sink_top_end(build(1)))
        plan2 = sink_bottom_start(sink_top_end(build(2)))
        return plan1 if len(plan1) <= len(plan2) else plan2
    return sink_bottom_start(sink_top_end(build(2)))


def registration_holes(count: int, diameter: float, parts: list[Part],
                       positions: list[tuple[float, float]] | None = None
                       ) -> tuple[list[Polygon] | None, int]:
    """Drill the manually given --hole-position holes. A single given
    position is mirrored into a second hole one default distance (3x the
    diameter) away. Layers are drilled only when all holes fit entirely
    (see subtract_holes). Returns (holes or None, number of layers they
    fit into)."""
    if count <= 0 or diameter <= 0 or not parts or not positions:
        return None, 0
    r = diameter / 2.0
    if len(positions) == 1 and count > 1:
        cx, cy = positions[0]
        positions = [(cx, cy), (cx + 3.0 * diameter, cy)]
    holes = [Point(x, y).buffer(r, resolution=32) for x, y in positions]
    placed = sum(1 for part in parts
                 if all(part.polygon.covers(h) for h in holes))
    if placed == 0:
        return None, 0
    return holes, placed


def subtract_holes(part_poly: Polygon, holes: list[Polygon]) -> Polygon:
    """Cut the registration holes into a layer. Drilling is all-or-nothing:
    a layer is drilled only when every hole fits entirely, so all drilled
    layers carry the same hole pattern."""
    if not all(part_poly.covers(h) for h in holes):
        return part_poly
    result = part_poly
    for hole in holes:
        result = result.difference(hole)
    return result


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
    parser.add_argument("--unfold-max-overlap", type=float, default=1.0,
                        metavar=_("PCT"),
                        help=_("--unfold: max allowed net self-overlap in "
                               "percent of the net area; fold edges are "
                               "converted to extra cuts until the nets "
                               "stay below it (default: 1.0; 0 disables "
                               "the extra cuts)"))
    parser.add_argument("--reduce-faces", type=float, default=None,
                        metavar=_("PCT"),
                        # no literal % here: argparse %-formats help
                        # strings, a bare percent would crash --help
                        help=_("Reduce the mesh to PCT percent of its "
                               "faces (low-poly conversion, e.g. 10 keeps "
                               "one tenth of the triangles) and write "
                               "INPUT-<pct>pct.stl; cannot be combined "
                               "with --interlock, --unfold or "
                               "--reconstruct"))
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
    if args.reduce_faces is not None:
        if args.interlock or args.unfold:
            raise SystemExit(
                _("--reduce-faces cannot be combined with --interlock "
                  "or --unfold."))
        if args.reconstruct:
            raise SystemExit(
                _("--reduce-faces cannot be combined with "
                  "--reconstruct."))
        if not args.input:
            raise SystemExit(_("--reduce-faces needs an input mesh."))
        if not 0 < args.reduce_faces <= 100:
            raise SystemExit(
                _("--reduce-faces PCT must be greater than 0 and at most "
                  "100."))
        # Imported lazily like the other mode modules; the reduced mesh
        # is written next to the input unless --model/--output-dir say
        # otherwise (slicer records that below for reduce.output_path).
        args._explicit_outdir = "--output-dir" in argv
        import reduce as reduce_module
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
        reconstruct_from_sheets(args.reconstruct, args.thickness,
                                model_out, args.hole_diameter)
        return
    if args.interlock:
        # Imported lazily: the interlock module shares this file's
        # infrastructure, and importing it here (instead of at the top)
        # keeps the stacked-mode startup free of the extra module.
        import interlock
        interlock.run(args)
        return
    if args.unfold:
        if args.interlock:
            raise SystemExit(
                _("--unfold cannot be combined with --interlock."))
        # Imported lazily for the same reason as interlock above.
        import unfold
        unfold.run(args)
        return
    if not args.input:
        raise SystemExit(
            _("Please provide an input mesh (STL/OBJ/PLY) or --reconstruct DIR."))

    thickness = 2.0 if args.thickness is None else args.thickness
    if thickness <= 0:
        raise SystemExit(_("--thickness must be greater than 0."))
    if args.workers < 0:
        raise SystemExit(_("--workers only accepts values >= 0."))

    mesh = load_mesh(args.input, args.scale, args.height)
    parts = slice_layers(mesh, thickness)
    if not parts:
        raise SystemExit(_("No cut contours produced – is the model extended along Z?"))
    parts = apply_kerf(parts, args.kerf)

    positions = parse_hole_positions(args.hole_position) if args.hole_position else None
    # --holes defaults to on: None means the flag was not given explicitly.
    if args.holes is not False or positions:
        if positions:
            holes, hole_parts = registration_holes(
                len(positions), args.hole_diameter, parts, positions)
            if holes is None:
                print(
                    _("WARNING: the requested hole position does not fit "
                      "entirely into any layer – no holes cut."),
                    file=sys.stderr,
                )
            else:
                parts = [Part(p.layer, p.z, subtract_holes(p.polygon, holes),
                              tag=p.tag)
                         for p in parts]
                print(_("Registration holes placed in {n} of {m} layers.").format(
                    n=hole_parts, m=len(parts)))
                if hole_parts < len(parts):
                    print(
                        _("Note: {n} layers have no room for the holes – align and "
                          "glue these by hand during assembly.").format(
                              n=len(parts) - hole_parts),
                        file=sys.stderr,
                    )
        else:
            plan = plan_hole_segments(parts, args.hole_diameter,
                                      _cover_map(parts, args.top_label))
            if not plan:
                print(
                    _("WARNING: no position found for the registration holes that fits "
                      "entirely into at least one layer – no holes cut."),
                    file=sys.stderr,
                )
            else:
                holes_by_layer = {}
                for l0, l1, seg_positions in plan:
                    for layer in range(l0, l1 + 1):
                        holes_by_layer.setdefault(layer, []).extend(seg_positions)
                r = args.hole_diameter / 2.0
                drilled = 0
                drilled_parts = []
                for p in parts:
                    seg_positions = holes_by_layer.get(p.layer)
                    if seg_positions:
                        hole_polys = [Point(x, y).buffer(r, resolution=32)
                                      for x, y in seg_positions]
                        if all(p.polygon.covers(h) for h in hole_polys):
                            p = Part(p.layer, p.z,
                                     subtract_holes(p.polygon, hole_polys),
                                     tag=p.tag)
                            drilled += 1
                    drilled_parts.append(p)
                parts = drilled_parts
                print(_("Registration holes: {n} segment(s), drilled in {d} of {m} "
                        "layers.").format(n=len(plan), d=drilled, m=len(parts)))
                for i, (l0, l1, seg_positions) in enumerate(plan, 1):
                    print(_("  segment {i}: layers {a}-{b} ({k} hole(s), dowel "
                            "length {l:.0f} mm)").format(
                                i=i, a=l0, b=l1, k=len(seg_positions),
                                l=(l1 - l0 + 1) * thickness))
                if drilled < len(parts):
                    outer = {parts[0].layer, parts[-1].layer} - set(holes_by_layer)
                    if parts[-1].layer in outer:
                        print(
                            _("Note: the top layer is not drilled – the dowels end "
                              "one layer below the top face in blind holes; align "
                              "and glue the top layer by hand during assembly."),
                            file=sys.stderr,
                        )
                    if parts[0].layer in outer:
                        print(
                            _("Note: the bottom layer is not drilled – the dowels start "
                              "one layer above the bottom face in blind holes; align "
                              "and glue the bottom layer by hand during assembly."),
                            file=sys.stderr,
                        )
                    n_roomless = len(parts) - drilled - len(outer)
                    if n_roomless > 0:
                        print(
                            _("Note: {n} layers have no room for the holes – align and "
                              "glue these by hand during assembly.").format(
                                  n=n_roomless),
                            file=sys.stderr,
                        )

    if args.layers:
        selected = set(parse_layers(args.layers))
        existing = {p.layer for p in parts}
        missing = sorted(selected - existing)
        if missing:
            shown = ", ".join(str(l) for l in missing[:10])
            if len(missing) > 10:
                shown += f", … ({len(missing)} total)"
            print(_("WARNING: layers {layers} do not exist – ignored.").format(
                layers=shown), file=sys.stderr)
        parts = [p for p in parts if p.layer in selected]
        if not parts:
            raise SystemExit(_("--layers: none of the selected layers exists "
                               "(model has {n} layers).").format(
                                   n=max(existing)))

    # ---- labels: plan BEFORE nesting, in model coordinates ----
    top_layer = max(p.layer for p in parts)
    top_parts = [p for p in parts if p.layer == top_layer]
    mirror_pts = None
    top_cover = None
    if args.label and args.top_label == "underside":
        # Cut the top layer mirrored so its label lands on the underside:
        # when it is glued label-down, the label disappears. The mirror line
        # goes through the dowel holes, so the dowels still line up.
        mirror_pts = _mirror_line(top_parts, args.hole_diameter)
        prev_parts = [p for p in parts if p.layer < top_layer]
        if prev_parts:
            prev_union = unary_union([p.polygon for p in prev_parts])
            top_cover = unary_union(
                [p.polygon for p in top_parts]).intersection(
                    _mirror_across_line(prev_union, *mirror_pts))
        for p in top_parts:
            p.polygon = _mirror_across_line(p.polygon, *mirror_pts)
            p.mirrored = True
        print(
            _("Note: the top layer is cut mirrored with the label on its "
              "underside (text ends in ' u') - glue it label-down; make "
              "sure both cardboard surfaces look alike."),
            file=sys.stderr,
        )

    label_covers: dict = {}
    if args.label:
        by_layer: dict[int, list] = {}
        for p in parts:
            by_layer.setdefault(p.layer, []).append(p.polygon)
        layers_sorted = sorted(by_layer)
        for i, n in enumerate(layers_sorted):
            if i + 1 < len(layers_sorted):
                label_covers[n] = unary_union(by_layer[layers_sorted[i + 1]])
            elif args.top_label == "underside":
                label_covers[n] = top_cover  # mirrored frame, may be None
            else:  # visible: the label deliberately stays readable
                label_covers[n] = None
        warn_outside: list[int] = []
        for p in parts:
            if p.layer == top_layer and args.top_label == "none":
                continue
            lbl = plan_label(p.polygon, p, label_covers.get(p.layer),
                             warn_outside)
            if lbl and p.mirrored:
                lbl = (lbl[0] + " u", *lbl[1:])
            p.label = lbl
        for n in sorted(set(warn_outside)):
            print(
                _("Note: layer {n}'s label does not fit into the area hidden "
                  "by the neighbouring layer - it was placed anywhere on the "
                  "contour and may stay visible after assembly.").format(n=n),
                file=sys.stderr,
            )

    cut_color = normalize_color(args.cut_color, "--cut-color")
    label_color = normalize_color(args.label_color, "--label-color")
    args.output_dir.mkdir(parents=True, exist_ok=True)

    if args.single_parts:
        order = sorted(range(len(parts)), key=lambda i: (parts[i].layer, i))
        for rank, i in enumerate(order, 1):
            part = parts[i]
            stem = args.output_dir / f"{rank:03d}"
            if "dxf" in args.format:
                export_single_part_dxf(part, stem.with_suffix(".dxf"),
                                       args.label, cut_color, label_color,
                                       args.kerf)
            if "svg" in args.format:
                export_single_part_svg(part, stem.with_suffix(".svg"),
                                       args.label, cut_color, label_color,
                                       args.kerf)
        print(_("Wrote files for {n} part(s) to {d}/").format(
            n=len(order), d=args.output_dir))
        return

    workers = args.workers or max(1, (os.cpu_count() or 2) - 2)
    if workers <= 1 or len(NEST_VARIANTS) <= 1:
        sheets = nest(parts, args.sheet_width, args.sheet_height, args.margin,
                      rotate=True)
    else:
        sheets = nest_parallel(parts, args.sheet_width, args.sheet_height,
                               args.margin, workers)
    print(_("{n} cardboard sheet(s) of {w} x {h} mm").format(
        n=len(sheets), w=args.sheet_width, h=args.sheet_height))

    tags = []
    for sheet in sheets:
        layers = sorted({p.part.layer for p in sheet.parts})
        tag = "+".join(f"{n:02d}" for n in layers)
        if len(tag) > 200:
            tag = f"{layers[0]:02d}-L{layers[-1]:02d}"
        tags.append(f"L{tag}")
    tag_counts = Counter(tags)
    for sheet, tag in zip(sheets, tags):
        stem = tag if tag_counts[tag] == 1 else f"{tag}_{sheet.index:02d}"
        if "dxf" in args.format:
            export_dxf(sheet, args.output_dir / f"{stem}.dxf", args.label,
                       cut_color, label_color, args.kerf)
        if "svg" in args.format:
            export_svg(sheet, args.output_dir / f"{stem}.svg", args.sheet_width,
                       args.sheet_height, args.label,
                       cut_color, label_color, args.kerf)
        print(_("  {stem}: {n} part(s)").format(stem=stem, n=len(sheet.parts)))
    print(_("Done: output in {d}/").format(d=args.output_dir))


if __name__ == "__main__":
    main()
