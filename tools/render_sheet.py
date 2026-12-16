#!/usr/bin/env python3
"""Render a cardboard-slicer SVG sheet to PNG (README example images).

Parses the sheet SVGs the slicer writes - both the layer/interlock
export with <path d="M ... L ... Z"> subpaths and the unfold export
with <polyline> elements - and draws them with matplotlib, honouring
the even-odd fill rule so pass holes stay visible as holes.

Usage: python3 tools/render_sheet.py sheet.svg out.png [dpi]
"""

import re
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.path import Path as MplPath
from matplotlib.patches import PathPatch

TOKEN = re.compile(r"[MLZmlz]|-?\d+(?:\.\d+)?(?:[eE][-+]?\d+)?")


def parse_path(d: str) -> tuple:
    """Parse an SVG path of M/L/Z subpaths (absolute coordinates -
    exactly what the slicer emits) into (vertices, codes)."""
    tokens = TOKEN.findall(d)
    verts: list[list[float]] = []
    codes: list[int] = []
    i = 0
    while i < len(tokens):
        if tokens[i] in "Mm":
            i += 1
            first = [float(tokens[i]), float(tokens[i + 1])]
            i += 2
            verts.append(first)
            codes.append(MplPath.MOVETO)
            # further coordinate pairs after M are implicit linetos
            while i < len(tokens) and tokens[i] not in "MLZmlz":
                verts.append([float(tokens[i]), float(tokens[i + 1])])
                codes.append(MplPath.LINETO)
                i += 2
        elif tokens[i] in "Ll":
            i += 1
            while i < len(tokens) and tokens[i] not in "MLZmlz":
                verts.append([float(tokens[i]), float(tokens[i + 1])])
                codes.append(MplPath.LINETO)
                i += 2
        elif tokens[i] in "Zz":
            # close the current subpath back to its start point
            for k in range(len(codes) - 1, -1, -1):
                if codes[k] == MplPath.MOVETO:
                    verts.append(verts[k])
                    codes.append(MplPath.CLOSEPOLY)
                    break
            i += 1
        else:
            raise ValueError(f"unexpected token {tokens[i]!r} in path")
    return verts, codes


def draw_path(ax, d: str, stroke: str, sheet_h: float) -> int:
    """Draw one <path> element (all subpaths, even-odd filled)."""
    verts, codes = parse_path(d)
    v = [[x, sheet_h - y] for x, y in verts]   # SVG is y-down
    ax.add_patch(PathPatch(
        MplPath(v, codes), facecolor="white", edgecolor=stroke,
        linewidth=0.6))
    return sum(1 for c in codes if c == MplPath.MOVETO)


def main() -> None:
    svg_path, png_path = Path(sys.argv[1]), Path(sys.argv[2])
    dpi = int(sys.argv[3]) if len(sys.argv) > 3 else 150
    text = svg_path.read_text(encoding="utf-8")

    vb = re.search(r'viewBox="0 0 ([\d.]+) ([\d.]+)"', text)
    w, h = float(vb.group(1)), float(vb.group(2))

    fig, ax = plt.subplots(figsize=(w / 25.4, h / 25.4), dpi=dpi)
    ax.set_xlim(0, w)
    ax.set_ylim(0, h)
    ax.set_aspect("equal")
    ax.axis("off")

    # groups carry the stroke colour; walk all elements in file order
    elem_re = re.compile(
        r'<g id="[^"]*"[^>]*?stroke="([^"]*)"'
        r'|<path d="([^"]+)"'
        r'|<polyline points="([^"]+)"'
        r'|<text x="([^"]+)" y="([^"]+)"[^>]*>([^<]*)</text>')
    stroke = "#000000"
    n_parts = 0
    for g, d, pts, tx, ty, label in elem_re.findall(text):
        if g:
            stroke = g
        elif d:
            n_parts += draw_path(ax, d, stroke, h)
        elif pts:
            n_parts += 1
            coords = [tuple(map(float, p.split(",")))
                      for p in pts.strip().split(" ")]
            coords = [(x, h - y) for x, y in coords]
            ax.plot([p[0] for p in coords], [p[1] for p in coords],
                    color=stroke, linewidth=0.6)
        elif label:
            ax.text(float(tx), h - float(ty), label, fontsize=3.2,
                    color="black", ha="left", va="center")

    fig.savefig(png_path, bbox_inches="tight", pad_inches=0.05)
    print(f"{png_path} ({n_parts} path part(s))")


if __name__ == "__main__":
    main()
