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

import os
import sys
from collections import Counter

from shapely.geometry import Point
from shapely.ops import unary_union

import slicer  # shared infrastructure; late import keeps CLI startup lean
from slicer import (NEST_VARIANTS, Part,
                    apply_kerf, export_dxf, export_single_part_dxf,
                    export_single_part_svg, export_svg, load_mesh,
                    nest, nest_parallel, normalize_color, parse_hole_positions,
                    parse_layers, plan_hole_segments, plan_label,
                    registration_holes, slice_layers, subtract_holes,
                    _cover_map, _mirror_across_line, _mirror_line)

# gettext placeholder, replaced by _setup_lang() at the entry point (same
# pattern as unfold.py/interlock.py - see interlock.py for the __main__
# dual-import rationale)
_ = str


def _setup_lang(lang: str | None) -> None:
    """Install the translator into slicer AND this module (same catalog)."""
    slicer.setup_i18n(lang)
    global _
    _ = slicer._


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
