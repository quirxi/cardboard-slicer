#!/usr/bin/env python3
"""Lasercut-Stacking-Slicer.

Zerlegt ein 3D-Modell (STL, OBJ, PLY) in horizontale Schichten und exportiert
die Schnittkonturen pro Kartonbogen als DXF und/oder SVG.

Beispiel:
    python3 slicer.py modell.stl --thickness 2 --format dxf svg --output-dir out
"""

from __future__ import annotations

import argparse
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
    mesh = trimesh.load(path, force="mesh")
    if not isinstance(mesh, trimesh.Trimesh):
        raise SystemExit(f"Konnte keine Mesh-Geometrie aus {path} laden.")
    if mesh.is_watertight is False:
        print(
            "WARNUNG: Mesh ist nicht wasserdicht – Schnittkonturen könnten lückenhaft sein.",
            file=sys.stderr,
        )
    extents = mesh.extents
    print(
        f"Modell geladen: {len(mesh.faces)} Dreiecke, "
        f"Abmessungen {extents[0]:.2f} x {extents[1]:.2f} x {extents[2]:.2f} mm"
    )
    if scale is not None and target_height is not None:
        raise SystemExit("--scale und --height können nicht kombiniert werden.")
    if target_height is not None:
        if extents[2] <= 0:
            raise SystemExit("Modell hat keine Ausdehnung in Z – Höhe kann nicht skaliert werden.")
        scale = float(target_height) / extents[2]
        print(f"Skaliere auf Zielhöhe {target_height} mm (Faktor {scale:.4f})")
    if scale is not None and scale != 1.0:
        mesh.apply_scale(scale)
        print(f"Skaliert um Faktor {scale}")
    return mesh


def slice_layers(mesh: trimesh.Trimesh, thickness: float) -> list[Part]:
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
            planar, _ = section.to_2D()
        except AttributeError:
            planar, _ = section.to_planar()
        for polygon in planar.polygons_full:
            parts.append(Part(layer=i + 1, z=z_mid, polygon=orient(polygon, 1.0)))
        if not planar.polygons_full:
            print(f"  Schicht {i + 1}: leer (übersprungen)", file=sys.stderr)
    print(f"{count} Schichten, {len(parts)} Konturteile geschnitten.")
    return parts


def apply_kerf(parts: list[Part], kerf: float) -> list[Part]:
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
    """Einfaches Shelf-Packen: Teile sortiert nach Höhe in Reihen ablegen."""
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
    cursor_x = cursor_y = shelf_h = 0.0
    sheet = None

    def new_sheet():
        nonlocal sheet, cursor_x, cursor_y, shelf_h
        sheet = Sheet(index=len(sheets) + 1)
        sheets.append(sheet)
        cursor_x = margin
        cursor_y = margin
        shelf_h = 0.0

    new_sheet()
    for part, poly, w, h in entries:
        if w > usable_w or h > usable_h:
            raise SystemExit(
                f"Teil der Schicht {part.layer} ({w:.1f} x {h:.1f} mm) passt nicht auf "
                f"den Bogen ({usable_w:.1f} x {usable_h:.1f} mm nutzbar). "
                "Bogengröße erhöhen oder Modell skalieren."
            )
        fits_row = cursor_x + w + margin <= sheet_w - margin
        fits_shelf = h <= shelf_h
        if fits_row and fits_shelf:
            minx, miny, _, _ = poly.bounds
            sheet.parts.append(Placed(part, cursor_x - minx, cursor_y - miny))
            cursor_x += w + margin
            continue
        if fits_row and not fits_shelf:
            cursor_y += (shelf_h + margin) if shelf_h > 0 else 0.0
            shelf_h = h
            cursor_x = margin
            if cursor_y + h + margin > sheet_h - margin:
                new_sheet()
                shelf_h = h
            minx, miny, _, _ = poly.bounds
            sheet.parts.append(Placed(part, cursor_x - minx, cursor_y - miny))
            cursor_x += w + margin
            continue
        if not fits_row and fits_shelf:
            next_shelf_y = cursor_y + (shelf_h + margin) if shelf_h > 0 else cursor_y
            if next_shelf_y + h + margin <= sheet_h - margin:
                cursor_y = next_shelf_y
                shelf_h = h
                cursor_x = margin
                minx, miny, _, _ = poly.bounds
                sheet.parts.append(Placed(part, cursor_x - minx, cursor_y - miny))
                cursor_x += w + margin
                continue
            new_sheet()
            shelf_h = h
            minx, miny, _, _ = poly.bounds
            sheet.parts.append(Placed(part, cursor_x - minx, cursor_y - miny))
            cursor_x += w + margin
            continue
        new_sheet()
        shelf_h = h
        minx, miny, _, _ = poly.bounds
        sheet.parts.append(Placed(part, cursor_x - minx, cursor_y - miny))
        cursor_x += w + margin
    return sheets


def registration_holes(count: int, diameter: float, parts: list[Part],
                       hole_distance: float | None = None
                       ) -> tuple[list[Polygon] | None, int]:
    """Passlöcher in Modellkoordinaten an der Position mit der größten Abdeckung
    über alle Schichten platzieren. Zwei Löcher erhalten mindestens
    hole_distance (Standard: 3x Durchmesser) Zentrumsabstand. Gibt (Löcher oder
    None, Anzahl Teile, in die sie passen) zurück."""
    if count <= 0 or diameter <= 0 or not parts:
        return None, 0
    r = diameter / 2.0
    rad = r + 0.5
    min_d = hole_distance if hole_distance and hole_distance > 0 else 3.0 * diameter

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
        # d = Abstand des Lochzentrums von der Mitte; Zentrumsabstand der Löcher = 2*d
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
    """Längstes Segment einer horizontalen Schnittgeometrie:
    (Länge, x-Mitte, y)."""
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
    """Label-Text, Schriftgröße und Position innerhalb des Teils wählen.

    Das Label steht konsequent am oberen Rand des freien Bereichs (Passlöcher
    und Kontur werden über Erosion berücksichtigt). Passt der volle Text nicht,
    werden Schriftgröße reduziert und der Text gekürzt; passt nichts, wird kein
    Label gesetzt.
    """
    pad = 0.5
    variants = [
        (f"L{part.layer:02d} z={part.z:.1f}mm", 4.0),
        (f"L{part.layer:02d}", 4.0),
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
    """SVG-Export mit y-Flip: Modell- und DXF-y zeigen nach oben, SVG-y nach
    unten – gespiegelt exportieren, damit beide Ansichten gleich orientiert sind."""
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
        f'<title>Kartonbogen {sheet.index:02d}</title>',
        f'<g id="CUT" inkscape:groupmode="layer" inkscape:label="CUT (schneiden)" '
        f'fill="none" stroke="{cut_color}" stroke-width="0.2">',
    ]
    for placed in sheet.parts:
        poly = placed.part.polygon
        lines.append(_polygon_svg(poly, placed.x, placed.y, sheet_h))
    lines.append("</g>")
    if label:
        lines.append(f'<g id="LABEL" inkscape:groupmode="layer" '
                     f'inkscape:label="LABEL (gravieren)" fill="{label_color}" '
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
    """Nächstgelegene DXF-Indexfarbe (ACI) zu einem Hex-Farbcode."""
    rgb = tuple(int(hex_color[i:i + 2], 16) for i in (1, 3, 5))
    palette = {
        1: (255, 0, 0), 2: (255, 255, 0), 3: (0, 255, 0), 4: (0, 255, 255),
        5: (0, 0, 255), 6: (255, 0, 255), 7: (255, 255, 255),
    }
    return min(palette, key=lambda c: sum((a - b) ** 2 for a, b in zip(palette[c], rgb)))


def normalize_color(value: str, name: str) -> str:
    """Farbangaben akzeptieren: '#RRGGBB', 'RRGGBB' oder einfache Namen."""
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
            f"Ungültiger Wert für {name}: '{value}' – erwartet #RRGGBB oder Farbname."
        )
    return v.upper()


def main(argv=None):
    parser = argparse.ArgumentParser(
        description="3D-Modell in Lasercut-Schichten für Karton-Stapelbau zerlegen."
    )
    parser.add_argument("input", type=Path, help="Eingabedatei: STL, OBJ oder PLY")
    parser.add_argument("--thickness", type=float, default=2.0,
                        help="Kartondicke / Schichtabstand in mm (Standard: 2)")
    parser.add_argument("--format", nargs="+", choices=["dxf", "svg"], default=["dxf", "svg"],
                        help="Ausgabeformate (Standard: dxf svg)")
    parser.add_argument("--output-dir", type=Path, default=Path("out"),
                        help="Ausgabeverzeichnis (Standard: ./out)")
    parser.add_argument("--sheet-width", type=float, default=600.0,
                        help="Breite des Kartonbogens in mm (Standard: 600)")
    parser.add_argument("--sheet-height", type=float, default=400.0,
                        help="Höhe des Kartonbogens in mm (Standard: 400)")
    parser.add_argument("--margin", type=float, default=5.0,
                        help="Abstand zwischen Teilen und zum Rand in mm (Standard: 5)")
    parser.add_argument("--kerf", type=float, default=0.0,
                        help="Laserstrahlbreite in mm für Kerb-Kompensation (Standard: 0)")
    parser.add_argument("--scale", type=float, default=None,
                        help="Modell uniform skalieren (Faktor)")
    parser.add_argument("--height", type=float, default=None,
                        help="Modell auf Zielhöhe in mm skalieren")
    parser.add_argument("--label", action=argparse.BooleanOptionalAction, default=True,
                        help="Schicht-Nummerierung auf jeden Teil gravieren (Standard: an)")
    parser.add_argument("--holes", type=int, default=0,
                        help="Anzahl Passlöcher für Ausrichtungs-Dowel (0-2); Position "
                             "mit größter Abdeckung über alle Schichten (Standard: 0)")
    parser.add_argument("--hole-diameter", type=float, default=4.0,
                        help="Durchmesser der Passlöcher in mm (Standard: 4)")
    parser.add_argument("--hole-distance", type=float, default=None,
                        help="Mindestrandabstand (Zentrum zu Zentrum) zwischen zwei "
                             "Passlöchern in mm (Standard: 3x --hole-diameter)")
    parser.add_argument("--cut-color", type=str, default="#FF0000",
                        help="Farbe der Schnittkonturen (#RRGGBB oder Name wie red/blue, "
                             "Standard: red)")
    parser.add_argument("--label-color", type=str, default="#0000FF",
                        help="Farbe der Beschriftung (#RRGGBB oder Name, Standard: blue)")
    args = parser.parse_args(argv)

    if args.thickness <= 0:
        parser.error("--thickness muss größer als 0 sein.")
    if not 0 <= args.holes <= 2:
        parser.error("--holes nur 0, 1 oder 2.")

    mesh = load_mesh(args.input, args.scale, args.height)
    parts = slice_layers(mesh, args.thickness)
    if not parts:
        raise SystemExit("Keine Schnittkonturen erzeugt – ist das Modell entlang Z ausgedehnt?")
    parts = apply_kerf(parts, args.kerf)

    holes = None
    if args.holes:
        holes, hole_parts = registration_holes(
            args.holes, args.hole_diameter, parts, args.hole_distance)
        if holes is None:
            print(
                "WARNUNG: Keine Position für Passlöcher gefunden, die in mindestens "
                "einer Schicht vollständig Platz hat – keine Löcher geschnitten.",
                file=sys.stderr,
            )
        else:
            parts = [Part(p.layer, p.z, subtract_holes(p.polygon, holes)) for p in parts]
            print(f"Passlöcher in {hole_parts} von {len(parts)} Schichten gesetzt.")
            if hole_parts < len(parts):
                print(
                    f"Hinweis: {len(parts) - hole_parts} Schichten (v. a. nahe der "
                    "Spitze) haben keinen Platz für die Löcher – diese beim "
                    "Zusammenbau ausgerichtet kleben.",
                    file=sys.stderr,
                )

    sheets = nest(parts, args.sheet_width, args.sheet_height, args.margin,
                  rotate=args.holes == 0)
    print(f"{len(sheets)} Kartonbogen(n) à {args.sheet_width} x {args.sheet_height} mm")

    cut_color = normalize_color(args.cut_color, "--cut-color")
    label_color = normalize_color(args.label_color, "--label-color")

    args.output_dir.mkdir(parents=True, exist_ok=True)
    for sheet in sheets:
        stem = f"bogen_{sheet.index:02d}"
        if "dxf" in args.format:
            export_dxf(sheet, args.output_dir / f"{stem}.dxf", args.thickness, args.label,
                       cut_color, label_color)
        if "svg" in args.format:
            export_svg(sheet, args.output_dir / f"{stem}.svg", args.sheet_width,
                       args.sheet_height, args.thickness, args.label,
                       cut_color, label_color)
        layers = [p.part.layer for p in sheet.parts]
        print(f"  {stem}: {len(sheet.parts)} Teile "
              f"(Schichten {min(layers)}–{max(layers)})")
    print(f"Fertig: Ausgabe in {args.output_dir}/")


if __name__ == "__main__":
    main()
