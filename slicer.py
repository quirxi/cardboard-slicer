#!/usr/bin/env python3
"""Lasercut stacking slicer.

Slices a 3D model (STL, OBJ, PLY) into horizontal layers and exports the cut
contours per cardboard sheet as DXF and/or SVG.

Example:
    python3 slicer.py model.stl --thickness 2 --format dxf svg --output-dir out
"""

from __future__ import annotations

import argparse
import gettext
import math
import re
import sys
from dataclasses import dataclass, field
from pathlib import Path

import ezdxf
import numpy as np
import trimesh
from shapely.geometry import LineString, Point, Polygon, box
from shapely.geometry.polygon import orient
from shapely.affinity import translate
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


@dataclass
class Placed:
    part: Part
    x: float
    y: float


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
    """Cut the mesh into horizontal layers at the mid-plane of each sheet."""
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
            planar = section.to_2D()[0]
        except AttributeError:
            planar = section.to_planar()[0]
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
        for polygon in closed:
            parts.append(Part(layer=i + 1, z=z_mid, polygon=orient(polygon, 1.0)))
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
            out.append(Part(part.layer, part.z, orient(grown, 1.0)))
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


def nest(parts: list[Part], sheet_w: float, sheet_h: float, margin: float,
         rotate: bool = True) -> list[Sheet]:
    """Shelf packing plus a relocation pass that fills gaps and hollow parts.

    Phase 1 packs parts into shelves (largest first, several rotation
    angles, first shelf with room on any sheet). Phase 2 then moves parts
    from later sheets into free space on earlier sheets using exact
    bottom-left-fill with contour-level clearance: anchors are derived from
    the bounding-box corners of already placed parts including their
    interior rings, so smaller parts fill notches and can be nested inside
    the hollow interior of ring-shaped parts. Hollows are filled
    target-driven (Russian-doll nesting): each round the largest hollow
    is filled with the largest part that fits into it, probing rotation
    candidates and exact contour clearance; newly created hollows are
    filled in later rounds. Empty sheets are dropped; if a part fits
    nowhere, the program aborts with a clear message.
    """
    usable_w = sheet_w - 2 * margin
    usable_h = sheet_h - 2 * margin

    entries = []
    for part in parts:
        cands = []
        for deg in (ROTATION_STEPS if rotate else (0,)):
            poly = rotate_poly(part.polygon, deg)
            w, h = bbox(poly)
            cands.append((poly, w, h))
        cands.sort(key=lambda c: (round(c[1] * c[2], 6), c[2]))
        fits_usable = [c for c in cands if c[1] <= usable_w and c[2] <= usable_h]
        if not fits_usable:
            w, h = bbox(part.polygon)
            entries.append((part, cands, None, w, h))
            continue
        best = fits_usable[0]
        entries.append((part, cands, best, best[1], best[2]))
    entries.sort(key=lambda e: (-(e[3] * e[4]), -max(e[3], e[4])))

    sheets: list[Sheet] = []
    shelves: list[dict] = []  # {idx, sheet, y, h, cursor_x} in creation order
    placed_by_sheet: dict[int, list] = {}   # sheet index -> [(poly, x0, y0, x1, y1)]
    anchors_by_sheet: dict[int, list] = {}  # sheet index -> sorted [(ax, ay, mode, hw, hh)]
    free_area: dict[int, float] = {}        # sheet index -> rough free area
    blf_fail_cache: dict[int, dict] = {}    # sheet index -> {try key ->
                                            # removal counter at failure}
    sheet_version: dict[int, int] = {}      # bumped on every placement change
    removal_count: dict[int, int] = {}      # bumped on every part removal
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
        blf_fail_cache[idx] = {}
        sheet_version[idx] = 0
        removal_count[idx] = 0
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
                pk: tuple = None, only: tuple = None):
        """Exact bottom-left-fill try on sheet idx; returns (poly, dx, dy).

        Anchors of mode 0 align the part's top-left corner, mode 1 centres
        the part on the anchor (used for hollow interiors). With
        only=<anchor> a single anchor is probed (fail_ver is skipped
        because a one-anchor probe is not a full no-fit scan)."""
        if only is None and sheet_version[idx] == fail_ver.get((pk, idx)):
            return None
        allow_positions = not (
            not hollow_only and free_area[idx] < min(c[1] * c[2] for c in cands))
        failed = blf_fail_cache.setdefault(idx, {})
        removals = removal_count[idx]
        tested_any = False
        anchors = [only] if only is not None else anchors_by_sheet[idx]
        for ax, ay, mode, hw, hh in anchors:
            if (hollow_only or not allow_positions) and mode != 1:
                continue
            tested_any = True
            for ci, (poly, w, h) in enumerate(cands):
                ck = (pk, ax, ay, mode, hw, hh, ci, hollow_only)
                if failed.get(ck) == removals:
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
                        failed[ck] = removals
                        continue
                return poly, dx, dy
        if not tested_any and only is None:
            fail_ver[(pk, idx)] = sheet_version[idx]
        return None

    def new_shelf_top(sheet: Sheet) -> float:
        sheet_shelves = [s for s in shelves if s["sheet"] is sheet]
        if not sheet_shelves:
            return sheet_h - margin
        last = sheet_shelves[-1]
        return last["y"] - last["h"] - margin

    def place(part, cand, shelf):
        poly, w, h = cand
        minx, _, _, maxy = poly.bounds
        dx = shelf["cursor_x"] - minx
        dy = shelf["y"] - maxy
        # poly may be a rotated variant - store it so exports use the same
        # orientation the placement was computed for.
        shelf["sheet"].parts.append(Placed(Part(part.layer, part.z, poly),
                                           dx, dy))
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

    # Phase 2: move parts into free space on other sheets, then drop sheets
    # that became empty. Sweep 1 consolidates earlier-ward (any free spot),
    # the hollow pass fills the largest hollow with the largest fitting
    # part. A part never returns to a sheet it already visited, which
    # keeps the passes finite.
    visited: dict = {}
    for idx, s in enumerate(sheets):
        for p in s.parts:
            visited.setdefault((p.part.layer, p.part.z), set()).add(idx)

    cands_cache: dict = {}

    def build_cands(part):
        key = (part.layer, part.z)
        if key not in cands_cache:
            cands = []
            for deg in (ROTATION_STEPS if rotate else (0,)):
                poly = rotate_poly(part.polygon, deg)
                w, h = bbox(poly)
                cands.append((poly, w, h))
            cands.sort(key=lambda c: (round(c[1] * c[2], 6), c[2]))
            cands_cache[key] = cands
        return cands_cache[key]

    min_dims_cache: dict = {}

    def part_min_dims(part):
        """Smallest bbox width/height over all rotation candidates."""
        key = (part.layer, part.z)
        if key not in min_dims_cache:
            cands = build_cands(part)
            min_dims_cache[key] = (min(c[1] for c in cands),
                                   min(c[2] for c in cands))
        return min_dims_cache[key]

    def try_move(src, placed_item, cands, dsts, hollow_only):
        src_sheet = sheets[src]
        key = (placed_item.part.layer, placed_item.part.z)
        seen = visited.setdefault(key, set())
        for dst in dsts:
            if dst == src or dst in seen or not sheets[dst].parts:
                continue
            res = blf_try(dst, cands, hollow_only,
                          (placed_item.part.layer, placed_item.part.z))
            if res:
                poly, dx, dy = res
                src_sheet.parts.remove(placed_item)
                bump(src)
                removal_count[src] += 1
                placed_by_sheet[src] = [
                    (translate(p.part.polygon, p.x, p.y),
                     *translate(p.part.polygon, p.x, p.y).bounds)
                    for p in src_sheet.parts]
                sheets[dst].parts.append(
                    Placed(Part(placed_item.part.layer, placed_item.part.z, poly),
                           dx, dy))
                register(dst, poly, dx, dy)
                bump(dst)
                seen.add(dst)
                return True
        return False

    def fill_hollow(dst: int, anchor: tuple) -> bool:
        """Move the largest part that fits into this hollow anchor."""
        _, _, _, hw, hh = anchor
        cands_all = []
        for src in range(len(sheets)):
            if src == dst or not sheets[src].parts:
                continue
            for placed_item in sheets[src].parts:
                w, h = bbox(placed_item.part.polygon)
                cands_all.append((-(w * h), src, placed_item))
        cands_all.sort(key=lambda t: t[0])
        for _, src, placed_item in cands_all:
            key = (placed_item.part.layer, placed_item.part.z)
            if dst in visited.setdefault(key, set()):
                continue
            mw, mh = part_min_dims(placed_item.part)
            if mw > hw - 2 * margin or mh > hh - 2 * margin:
                continue
            res = blf_try(dst, build_cands(placed_item.part), True, key,
                          only=anchor)
            if res:
                poly, dx, dy = res
                src_sheet = sheets[src]
                src_sheet.parts.remove(placed_item)
                bump(src)
                removal_count[src] += 1
                placed_by_sheet[src] = [
                    (translate(p.part.polygon, p.x, p.y),
                     *translate(p.part.polygon, p.x, p.y).bounds)
                    for p in src_sheet.parts]
                sheets[dst].parts.append(
                    Placed(Part(placed_item.part.layer, placed_item.part.z, poly),
                           dx, dy))
                register(dst, poly, dx, dy)
                bump(dst)
                visited[key].add(dst)
                return True
        return False

    for _ in range(8):
        moved = False
        # consolidation: move parts of later sheets into free shelf space
        for src in range(len(sheets) // 2, len(sheets)):
            for placed_item in sorted(
                    list(sheets[src].parts),
                    key=lambda p: bbox(p.part.polygon)[0] * bbox(p.part.polygon)[1]):
                if try_move(src, placed_item, build_cands(placed_item.part),
                            range(src), False):
                    moved = True
        # hollow interiors: largest hole first, largest fitting part wins
        targets = []
        for idx in range(len(sheets)):
            if not sheets[idx].parts:
                continue
            for anchor in anchors_by_sheet[idx]:
                if anchor[2] == 1:
                    targets.append((anchor[3] * anchor[4], idx, anchor))
        targets.sort(key=lambda t: -t[0])
        for _, dst, anchor in targets:
            if fill_hollow(dst, anchor):
                moved = True
        if not moved:
            break
    sheets = [s for s in sheets if s.parts]
    for i, s in enumerate(sheets):
        s.index = i + 1
    return sheets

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


def registration_holes(count: int, diameter: float, parts: list[Part],
                       hole_distance: float | None = None,
                       positions: list[tuple[float, float]] | None = None
                       ) -> tuple[list[Polygon] | None, int]:
    """Place registration holes in model coordinates. With positions given,
    they are used directly (a single given position is mirrored for two
    holes); otherwise the position with the best coverage across all layers
    is searched. Two holes keep a centre-to-centre distance of at least
    hole_distance (default: 3x the diameter). Returns (holes or None, number
    of layers they fit into)."""
    if count <= 0 or diameter <= 0 or not parts:
        return None, 0
    r = diameter / 2.0
    rad = r + 0.5
    min_d = hole_distance if hole_distance and hole_distance > 0 else 3.0 * diameter

    if positions:
        if count == 1:
            positions = positions[:1]
        elif len(positions) == 1:
            cx, cy = positions[0]
            positions = [(cx, cy), (cx + min_d, cy)]
        holes = [Point(x, y).buffer(r, resolution=32) for x, y in positions]
        placed = sum(1 for part in parts
                     if all(part.polygon.covers(h) for h in holes))
        if placed == 0:
            return None, 0
        return holes, placed

    candidates = set()
    for part in parts:
        poly = part.polygon
        c = poly.centroid
        candidates.add((round(c.x, 1), round(c.y, 1)))
        for x, y in poly.exterior.coords:
            candidates.add((round(x, 1), round(y, 1)))

    def coverage(x: float, y: float) -> int:
        zone = Point(x, y).buffer(rad, resolution=16)
        return sum(1 for p in parts if p.polygon.covers(zone))

    best_single = max(coverage(x, y) for x, y in candidates)
    if best_single == 0:
        return None, 0
    cx, cy = max(candidates, key=lambda pt: coverage(*pt))

    if count == 1:
        positions = [(cx, cy)]
    else:
        best_pair = None
        # d = distance of a hole centre from the middle; centre-to-centre distance = 2*d
        for d10 in range(int(min_d * 5), 600, 5):
            d = d10 / 10.0
            n = coverage(cx - d, cy) + coverage(cx + d, cy) - best_single
            if best_pair is None or n > best_pair[0] or (n == best_pair[0] and d > best_pair[1]):
                best_pair = (n, d)
        _, d = best_pair
        positions = [(cx - d, cy), (cx + d, cy)]

    holes = [Point(x, y).buffer(r, resolution=32) for x, y in positions]
    placed = sum(1 for part in parts
                 if all(part.polygon.covers(h) for h in holes))
    if placed == 0:
        return None, 0
    return holes, placed


def subtract_holes(part_poly: Polygon, holes: list[Polygon]) -> Polygon:
    result = part_poly
    for hole in holes:
        if result.covers(hole):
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


def label_placement(poly: Polygon, part: Part, thickness: float
                    ) -> tuple[str, float, float, float] | None:
    """Choose label text, font size and position inside the part.

    The label sits consistently at the top of the free area (registration
    holes and the contour are respected via erosion). If the full text does
    not fit, the font size is reduced and the text shortened; if nothing fits,
    no label is placed.
    """
    pad = 0.5
    variants = [
        ("L{layer:02d} z={z:.1f}mm".format(layer=part.layer, z=part.z), 4.0),
        ("L{layer:02d}".format(layer=part.layer), 4.0),
        (f"{part.layer}", 4.0),
    ]
    for text, max_fs in variants:
        fs = max_fs
        while fs >= 1.2:
            half_h = fs / 2.0 + pad
            band = poly.buffer(-half_h, join_style=2)
            if not band.is_empty and band.area > 0:
                minx, miny, maxx, maxy = band.bounds
                need = len(text) * 0.62 * fs
                y = maxy
                step = max(0.25, (maxy - miny) / 40.0)
                while y >= miny:
                    length, cx, _ = _widest_segment(
                        band.intersection(LineString([(minx, y), (maxx, y)])))
                    if length >= need:
                        return text, round(fs, 2), round(cx, 2), round(y, 2)
                    y -= step
            fs -= 0.25
    return None


def export_dxf(sheet: Sheet, path: Path, thickness: float, label: bool,
               cut_color: str = "#FF0000", label_color: str = "#0000FF"):
    """Export one sheet as DXF (y-up, millimetre units)."""
    doc = ezdxf.new("R2010", setup=True)
    doc.units = ezdxf.units.MM
    msp = doc.modelspace()
    doc.layers.add("CUT", color=hex_to_aci(cut_color))
    doc.layers.add("LABEL", color=hex_to_aci(label_color))
    for placed in sheet.parts:
        poly = placed.part.polygon
        _add_polygon_dxf(msp, poly, placed.x, placed.y)
    if label:
        for placed in sheet.parts:
            poly = placed.part.polygon
            placement = label_placement(poly, placed.part, thickness)
            if placement is None:
                continue
            text, fs, lx, ly = placement
            cx, cy = lx + placed.x, ly + placed.y
            msp.add_text(
                text,
                dxfattribs={"layer": "LABEL", "height": fs},
            ).set_placement((cx, cy), align=ezdxf.enums.TextEntityAlignment.MIDDLE_CENTER)
    doc.saveas(path)


def _add_polygon_dxf(msp, poly: Polygon, dx: float, dy: float):
    pts = [(x + dx, y + dy) for x, y in poly.exterior.coords]
    msp.add_lwpolyline(pts, dxfattribs={"layer": "CUT", "closed": True})
    for ring in poly.interiors:
        pts = [(x + dx, y + dy) for x, y in ring.coords]
        msp.add_lwpolyline(pts, dxfattribs={"layer": "CUT", "closed": True})


def export_svg(sheet: Sheet, path: Path, sheet_w: float, sheet_h: float,
               thickness: float, label: bool,
               cut_color: str = "#FF0000", label_color: str = "#0000FF"):
    """SVG export with a y-flip: model and DXF y point up, SVG y points down –
    mirror on export so both views show the same orientation."""
    return _export_svg_inner(sheet, path, sheet_w, sheet_h, thickness, label,
                             cut_color, label_color)


def _export_svg_inner(sheet: Sheet, path: Path, sheet_w: float, sheet_h: float,
                      thickness: float, label: bool,
                      cut_color: str = "#FF0000", label_color: str = "#0000FF"):
    lines = [
        '<?xml version="1.0" encoding="UTF-8"?>',
        f'<svg xmlns="http://www.w3.org/2000/svg" '
        f'xmlns:inkscape="http://www.inkscape.org/namespaces/inkscape" '
        f'width="{sheet_w}mm" height="{sheet_h}mm" '
        f'viewBox="0 0 {sheet_w} {sheet_h}">',
        f'<title>Cardboard sheet {sheet.index:02d}</title>',
        f'<g id="CUT" inkscape:groupmode="layer" inkscape:label="CUT (cut)" '
        f'fill="none" stroke="{cut_color}" stroke-width="0.2">',
    ]
    for placed in sheet.parts:
        poly = placed.part.polygon
        lines.append(_polygon_svg(poly, placed.x, placed.y, sheet_h))
    lines.append("</g>")
    if label:
        lines.append(f'<g id="LABEL" inkscape:groupmode="layer" '
                     f'inkscape:label="LABEL (engrave)" fill="{label_color}" '
                     f'stroke="none" font-family="sans-serif" font-size="4" '
                     f'text-anchor="middle" dominant-baseline="central">')
        for placed in sheet.parts:
            poly = placed.part.polygon
            placement = label_placement(poly, placed.part, thickness)
            if placement is None:
                continue
            text, fs, lx, ly = placement
            cx, cy = lx + placed.x, sheet_h - (ly + placed.y)
            lines.append(
                f'<text x="{cx:.2f}" y="{cy:.2f}" font-size="{fs}">{text}</text>'
            )
        lines.append("</g>")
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
    parser.add_argument("input", type=Path, help=_("Input file: STL, OBJ or PLY"))
    parser.add_argument("--thickness", type=float, default=2.0, metavar=_("MM"),
                        help=_("Cardboard thickness / layer spacing in mm (default: 2)"))
    parser.add_argument("--format", nargs="+", choices=["dxf", "svg"], default=["dxf", "svg"],
                        help=_("Output formats (default: dxf svg)"))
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
    parser.add_argument("--holes", type=int, default=0, metavar=_("COUNT"),
                        help=_("Number of registration holes for alignment dowels "
                               "(0-2); placed at the position with the best coverage "
                               "across all layers (default: 0)"))
    parser.add_argument("--hole-diameter", type=float, default=4.0, metavar=_("MM"),
                        help=_("Diameter of the registration holes in mm (default: 4)"))
    parser.add_argument("--hole-distance", type=float, default=None, metavar=_("MM"),
                        help=_("Minimum centre-to-centre distance between two "
                               "registration holes in mm (default: 3x --hole-diameter)"))
    parser.add_argument("--hole-position", type=str, default=None, metavar=_("POS"),
                        help=_("Manual registration hole position(s) in model "
                               "coordinates as x,y; two positions separated by ';' "
                               "(default: automatic placement)"))
    parser.add_argument("--cut-color", type=str, default="#FF0000", metavar=_("COLOR"),
                        help=_("Color of the cut contours (#RRGGBB or a name like "
                               "red/blue, default: red)"))
    parser.add_argument("--label-color", type=str, default="#0000FF", metavar=_("COLOR"),
                        help=_("Color of the labels (#RRGGBB or a name, default: blue)"))
    parser.add_argument("--lang", type=str, default="auto", choices=["auto", "en", "de"],
                        help=_("Language for messages (default: auto = environment)"))
    return parser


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

    if args.thickness <= 0:
        raise SystemExit(_("--thickness must be greater than 0."))
    if not 0 <= args.holes <= 2:
        raise SystemExit(_("--holes only accepts 0, 1 or 2."))

    mesh = load_mesh(args.input, args.scale, args.height)
    parts = slice_layers(mesh, args.thickness)
    if not parts:
        raise SystemExit(_("No cut contours produced – is the model extended along Z?"))
    parts = apply_kerf(parts, args.kerf)

    holes = None
    positions = parse_hole_positions(args.hole_position) if args.hole_position else None
    hole_count = args.holes if args.holes > 0 else (len(positions) if positions else 0)
    if hole_count:
        holes, hole_parts = registration_holes(
            hole_count, args.hole_diameter, parts, args.hole_distance, positions)
        if holes is None:
            if positions:
                print(
                    _("WARNING: the requested hole position does not fit "
                      "entirely into any layer – no holes cut."),
                    file=sys.stderr,
                )
            else:
                print(
                    _("WARNING: no position found for the registration holes that fits "
                      "entirely into at least one layer – no holes cut."),
                    file=sys.stderr,
                )
        else:
            parts = [Part(p.layer, p.z, subtract_holes(p.polygon, holes)) for p in parts]
            print(_("Registration holes placed in {n} of {m} layers.").format(
                n=hole_parts, m=len(parts)))
            if hole_parts < len(parts):
                print(
                    _("Note: {n} layers (mostly near the tip) have no room for the "
                      "holes – align and glue these by hand during assembly.").format(
                          n=len(parts) - hole_parts),
                    file=sys.stderr,
                )

    sheets = nest(parts, args.sheet_width, args.sheet_height, args.margin,
                  rotate=True)
    print(_("{n} cardboard sheet(s) of {w} x {h} mm").format(
        n=len(sheets), w=args.sheet_width, h=args.sheet_height))

    cut_color = normalize_color(args.cut_color, "--cut-color")
    label_color = normalize_color(args.label_color, "--label-color")

    args.output_dir.mkdir(parents=True, exist_ok=True)
    for sheet in sheets:
        stem = f"sheet_{sheet.index:02d}"
        if "dxf" in args.format:
            export_dxf(sheet, args.output_dir / f"{stem}.dxf", args.thickness, args.label,
                       cut_color, label_color)
        if "svg" in args.format:
            export_svg(sheet, args.output_dir / f"{stem}.svg", args.sheet_width,
                       args.sheet_height, args.thickness, args.label,
                       cut_color, label_color)
        layers = [p.part.layer for p in sheet.parts]
        print(_("  {stem}: {n} parts (layers {a}–{b})").format(
            stem=stem, n=len(sheet.parts), a=min(layers), b=max(layers)))
    print(_("Done: output in {d}/").format(d=args.output_dir))


if __name__ == "__main__":
    main()
