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
import sys
from dataclasses import dataclass, field
from pathlib import Path

import ezdxf
import numpy as np
import trimesh
from shapely.geometry import LineString, Point, Polygon
from shapely.geometry.polygon import orient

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
            raise SystemExit(
                _("trimesh needs the missing module '{mod}' for polygon handling – "
                  "install it with: pip install {mod}").format(mod=exc.name))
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


def nest(parts: list[Part], sheet_w: float, sheet_h: float, margin: float,
         rotate: bool = True) -> list[Sheet]:
    """Simple shelf packing: place parts in rows, sorted by height.

    Filling starts at the top edge of the sheet and continues downwards, so
    both the DXF (y-up) and the SVG (y-down) view show the stack growing from
    the top edge of the sheet.
    """
    entries = []
    for part in parts:
        poly = part.polygon
        w, h = bbox(poly)
        if rotate and h > w:
            poly = Polygon([(p[1], -p[0]) for p in poly.exterior.coords],
                           [[(p[1], -p[0]) for p in r.coords] for r in poly.interiors])
            poly = orient(poly, 1.0)
            w, h = h, w
        entries.append((part, poly, w, h))
    entries.sort(key=lambda e: e[3], reverse=True)

    usable_w = sheet_w - 2 * margin
    usable_h = sheet_h - 2 * margin

    sheets: list[Sheet] = []
    cursor_x = 0.0
    cursor_y = 0.0
    shelf_h = 0.0
    sheet = None

    def new_sheet():
        nonlocal sheet, cursor_x, cursor_y, shelf_h
        sheet = Sheet(index=len(sheets) + 1)
        sheets.append(sheet)
        cursor_x = margin
        cursor_y = sheet_h - margin
        shelf_h = 0.0

    def place(part, poly, w, h):
        nonlocal cursor_x
        minx, _, _, maxy = poly.bounds
        # poly may be the 90deg-rotated variant - store it so exports use the
        # same orientation the placement was computed for.
        sheet.parts.append(Placed(Part(part.layer, part.z, poly),
                                  cursor_x - minx, cursor_y - maxy))
        cursor_x += w + margin

    def next_row(h: float) -> bool:
        """Start a new shelf on the current sheet; True if the part fits."""
        nonlocal cursor_x, cursor_y, shelf_h
        top = cursor_y - (shelf_h + margin) if shelf_h > 0 else cursor_y
        if top - h >= margin:
            cursor_y = top
            cursor_x = margin
            shelf_h = h
            return True
        return False

    new_sheet()
    too_big: list[tuple[int, float, float]] = []
    for part, poly, w, h in entries:
        if w > usable_w or h > usable_h:
            too_big.append((part.layer, w, h))
            continue
        fits_row = cursor_x + w + margin <= sheet_w - margin
        fits_shelf = h <= shelf_h
        if fits_row and fits_shelf:
            place(part, poly, w, h)
            continue
        if (fits_row or fits_shelf) and next_row(h):
            place(part, poly, w, h)
            continue
        new_sheet()
        shelf_h = h
        place(part, poly, w, h)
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
