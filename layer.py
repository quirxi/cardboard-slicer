#!/usr/bin/env python3
"""Layering mode: slice a mesh into stacked cardboard sheets.

Mode module behind the default (and the explicit ``--layer``) mode:
the mesh is cut into horizontal layers at ``--thickness`` spacing,
registration holes and labels are planned, and the contours are nested
onto laser-ready sheets (SVG/DXF). Kept separate from ``slicer.py``
(which stays the CLI entry point plus the shared infrastructure used
by layer/interlock/unfold/reduce alike) so the three modes stay cleanly
encapsulated for a future GUI.

Shared infrastructure (mesh loading, nesting, sheets, colours, i18n)
comes from slicer; every layering-specific decision lives in this
module.
"""

from __future__ import annotations

import math
import os
import sys
from collections import Counter

import numpy as np
import shapely
import trimesh
from shapely.affinity import affine_transform, rotate, translate
from shapely.geometry import Point, Polygon
from shapely.geometry.polygon import orient
from shapely.ops import unary_union

import slicer  # shared infrastructure; late import keeps CLI startup lean
from slicer import (NEST_VARIANTS, Part, _LABEL_RE,
                    _check_triangulation_engine, _sheet_kerf,
                    export_dxf, export_single_part_dxf,
                    export_single_part_svg, export_svg, load_mesh,
                    nest, nest_parallel, normalize_color, parse_sheet_dxf,
                    parse_sheet_svg, plan_label, slice_layers)

# gettext placeholder, replaced by _setup_lang() at the entry point (same
# pattern as unfold.py/interlock.py - see interlock.py for the __main__
# dual-import rationale)
_ = str


def _setup_lang(lang: str | None) -> None:
    """Install the translator into slicer AND this module (same catalog)."""
    slicer.setup_i18n(lang)
    global _
    _ = slicer._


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
    # which layers' eroded contours contain each grid point, as a bool
    # matrix (layers x points) instead of one big-int bitmask per point:
    # the leading-run count of a PAIR then collapses to the integer
    # identity lead(A & B) == min(lead(A), lead(B)), so the pairwise
    # search needs no per-pair Python bit loop at all
    contain = np.zeros((len(eros), xf.size), dtype=bool)
    for li, e in enumerate(eros):
        if not e.is_empty:
            contain[li, np.nonzero(shapely.contains_xy(e, xf, yf))[0]] = True
    lead1 = contain.cumprod(axis=0).sum(axis=0)   # leading layers per point
    bits = contain.sum(axis=0)                    # layers carried per point
    if forbid:
        ok = np.ones(xf.shape, dtype=bool)
        for fx, fy, fd in forbid:
            ok &= (xf - fx) ** 2 + (yf - fy) ** 2 >= fd * fd
        bad = np.flatnonzero(~ok)
        contain[:, bad] = False
        lead1[bad] = 0
        bits[bad] = 0
    if count == 1:
        idx = np.flatnonzero(bits > 0)
        if idx.size == 0:
            return None, 0
        d = np.zeros(idx.size)
        if forbid:
            d = np.full(idx.size, np.inf)
            for fx, fy, fd in forbid:
                d = np.minimum(d, (xf[idx] - fx) ** 2 + (yf[idx] - fy) ** 2)
        # lexicographic maximum of (lead, d, bit_count), first index on
        # ties - the same strict-improvement order as the old scan
        L = lead1[idx].max()
        sel = lead1[idx] == L
        D = d[sel].max()
        sel &= d == D
        B = bits[idx][sel].max()
        sel &= bits[idx] == B
        best_j = int(idx[sel][0])
        best_lead = int(L)
        pos = (float(xf[best_j]), float(yf[best_j]))
        if forbid:
            pos = _refine_hole_pos(np.array(eros[:best_lead], dtype=object),
                                   pos, forbid, step)
        return [pos], best_lead
    order = sorted(range(xf.size), key=lambda j: (-bits[j], j))
    best = None  # (leading layers, distance^2, index a, index b)
    for ii, a in enumerate(order):
        if best is not None and bits[a] < best[0]:
            break
        bs = order[ii + 1:]
        if best is not None:
            # the old scan broke at the first b whose bit_count dropped
            # below the best lead; bit_count is non-increasing along
            # `order`, so the same truncation applies upfront
            for k, b in enumerate(bs):
                if bits[b] < best[0]:
                    bs = bs[:k]
                    break
        if not bs:
            continue
        barr = np.array(bs)
        d2 = (xf[barr] - xf[a]) ** 2 + (yf[barr] - yf[a]) ** 2
        keep = d2 >= min_d * min_d
        barr = barr[keep]
        if barr.size == 0:
            continue
        d2 = d2[keep]
        leadp = np.minimum(lead1[a], lead1[barr])
        L = int(leadp.max())
        sel = leadp == L
        D = d2[sel].max()
        j = np.flatnonzero(sel & (d2 == D))[0]
        cand = (L, float(d2[j]), a, int(barr[j]))
        if best is None or cand[0] > best[0] or (cand[0] == best[0]
                                                 and cand[1] > best[1]):
            best = cand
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

# ---------------------------------------------------------------------------
# layering pipeline (CLI entry)
# ---------------------------------------------------------------------------

def run(args) -> None:
    """Run the layering pipeline from the CLI (the default mode).

    Args:
        args: Parsed CLI arguments (validated upstream: no
            ``--interlock``/``--unfold`` combination).
    """
    _setup_lang(args.lang)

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


def reconstruct_run(args, model_out: Path) -> None:
    """Rebuild a stacked model from its sheets (CLI entry).

    Args:
        args: Parsed CLI arguments (``args.reconstruct`` holds the
            sheet directory).
        model_out: Output mesh path.
    """
    _setup_lang(args.lang)
    reconstruct_from_sheets(args.reconstruct, args.thickness, model_out,
                            args.hole_diameter)
