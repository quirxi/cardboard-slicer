#!/usr/bin/env python3
"""Interlock mode: vertical slot-together construction.

Instead of horizontal stacked layers, the model is cut along two families
of parallel (usually vertical) planes. Each family produces flat plate
profiles; at every crossing where both plates have material, both receive
a through-slot, so the plates weave together into a self-supporting grid
- the classic slot-together system of dinosaur puzzles and flat-pack
furniture.

The plane families are fully parameterised by their plane normals:
`--interlock-angle` sets the azimuth between the two families (90 = the
classic cross) and `--interlock-tilt` leans each family out of the
vertical. Whatever the parameters, only the dihedral angle between two
crossing plates matters for the joint: the intersection of two planes is
always a straight line, so a slot is always a straight band of width
t / sin(dihedral) in each plate. Both plates get through-slots, so the
plates complement each other in the weave (the classic cross-lap joint).

Shared infrastructure (mesh loading, nesting, SVG/DXF export, colours)
comes from slicer; only the names imported below are shared and every
interlock-specific decision lives in this module.
"""

from __future__ import annotations

import dataclasses
import gettext
import math
import os
import re
import sys
from pathlib import Path

import numpy as np
from shapely.geometry import LineString, Polygon
from shapely.ops import unary_union
from shapely.validation import make_valid
import trimesh

import slicer
from slicer import (DOMAIN, LOCALE_DIR, Part,
                    export_dxf, export_single_part_dxf,
                    export_single_part_svg, export_svg, load_mesh,
                    nest_parallel, normalize_color, plan_label)

_ = gettext.NullTranslations().gettext  # replaced by _setup_lang()

# Extra clearance added to every slot so the mating plate slides in even
# with a perfect (kerf 0) cut. Real cuts should pass --kerf, which widens
# the slots further by half the beam width on each side.
SLOT_CLEARANCE = 0.25
# Slot segments are extended by this overshoot past the ends of the other
# plate's material. When that material ends exactly at the plate edge (the
# usual case for full-width crossings), an exact clip would leave a
# zero-width bridge in the difference and a self-intersecting contour after
# coordinate rounding; the tiny overshoot makes the slot cut through
# cleanly. 0.05 mm is far below the laser kerf - physically invisible.
SLOT_END_OVERSHOOT = 0.05

# Minimum distance between two planes of one family: adjacent crossings
# must not merge their slots, or a plate gets cut in two.
MIN_GAP_MARGIN = 1.0

# Surface sampling for the adaptive spacing heuristic (deterministic,
# like the reconstruction checks).
ADAPTIVE_SAMPLES = 5000
ADAPTIVE_SEED = 42

# Cross-section pieces smaller than this are stray slivers near tangent
# planes, not usable plates.
MIN_PLATE_AREA_PER_T2 = 4.0
MIN_PLATE_AREA_FLOOR = 25.0
# Finished cut components below this area are uncuttable debris (e.g. the
# tiny wedge left between two slot bands that kerf expansion pushed
# together); they are dropped after finishing.
MIN_COMPONENT_AREA = 1.0


def _setup_lang(lang: str | None) -> None:
    """Install the translator into slicer AND this module (same catalog).

    When slicer.py runs as a script, its module-level `_` lives in the
    __main__ copy, while this module imports slicer.py a second time as
    the module object named `slicer` - with its own, untranslated `_`.
    Calling slicer.setup_i18n here installs the translator into THAT
    module (plus argparse), and interlock._ aliases the same call, so
    every shared function prints in the chosen language."""
    slicer.setup_i18n(lang)
    global _
    _ = slicer._


# ---------------------------------------------------------------------------
# Plane families
# ---------------------------------------------------------------------------

class Family:
    """One family of parallel cutting planes.

    The planes are {p : (p - centre) . normal == s} for the offsets `s`.
    (u, v) is a fixed right-handed in-plane basis (u x v = normal) shared
    by every plane of the family. This is the lesson from the stacked-mode
    frame bug (PR #42): never trust the per-section local frames that
    trimesh's to_2D() returns - project everything into one consistent
    family frame instead.
    """

    def __init__(self, name: str, normal: np.ndarray, centre: np.ndarray):
        self.name = name
        self.normal = normal
        self.centre = centre
        self.offsets: list[float] = []
        # In-plane basis: u as horizontal as possible, v completes the
        # right-handed triple (u, v, normal).
        tmp = np.array([0.0, 0.0, 1.0])
        if abs(float(normal @ tmp)) > 0.9:
            tmp = np.array([1.0, 0.0, 0.0])
        self.u = tmp - float(tmp @ normal) * normal
        self.u /= np.linalg.norm(self.u)
        self.v = np.cross(normal, self.u)

    def origin(self, s: float) -> np.ndarray:
        """A 3D point on the plane with offset `s`."""
        return self.centre + s * self.normal

    def to_plane_2d(self, points: np.ndarray, s: float) -> np.ndarray:
        """Project 3D points lying on the plane with offset `s` into the
        family's (u, v) coordinates."""
        rel = points - self.origin(s)
        return np.column_stack([rel @ self.u, rel @ self.v])

    def from_plane_2d(self, pts2: np.ndarray, s: float) -> np.ndarray:
        """Map (u, v) coordinates on the plane with offset `s` back to 3D."""
        return (self.origin(s)
                + pts2[:, 0:1] * self.u + pts2[:, 1:2] * self.v)


def _family_normal(azimuth_deg: float, tilt_deg: float) -> np.ndarray:
    """Plane normal of one family: `azimuth_deg` in the xy-plane, tilted
    `tilt_deg` out of the vertical plane (tilt 0 = vertical planes)."""
    a = math.radians(azimuth_deg)
    b = math.radians(tilt_deg)
    n = np.array([math.cos(b) * math.cos(a),
                  math.cos(b) * math.sin(a),
                  math.sin(b)])
    return n / np.linalg.norm(n)


def _dihedral_deg(fa: Family, fb: Family) -> float:
    """Angle (degrees, 0..180) between the two families' planes."""
    cos_d = float(np.clip(fa.normal @ fb.normal, -1.0, 1.0))
    return math.degrees(math.acos(cos_d))


def _mesh_half_extent(mesh: trimesh.Trimesh, normal: np.ndarray,
                      centre: np.ndarray) -> float:
    """Half-extent of the mesh along `normal`, measured from `centre`
    (the bounds centre, so the projection is symmetric)."""
    corners = np.array([[x, y, z]
                        for x in mesh.bounds[:, 0]
                        for y in mesh.bounds[:, 1]
                        for z in mesh.bounds[:, 2]])
    return float(((corners - centre) @ normal).max())


# ---------------------------------------------------------------------------
# Plane spacing: uniform and adaptive (quantile-based)
# ---------------------------------------------------------------------------

def _uniform_offsets(full_extent: float, spacing: float) -> list[float]:
    """Symmetric uniform grid centred on 0, covering +-full_extent/2.

    The outermost planes stay inside the model by up to one spacing, which
    avoids degenerate tangent-plane slivers at the extremes."""
    half_count = max(1, int(math.floor((full_extent / 2.0) / spacing)))
    return [k * spacing for k in range(-half_count, half_count + 1)]


def _auto_spacing(full_extent: float, t: float, min_gap: float) -> float:
    """Auto plane spacing: a plate count that scales with the model size
    and the material thickness, clamped to a sane range."""
    count = int(round(full_extent / max(8.0 * t, 1e-9)))
    count = max(3, min(count, 12))
    return max(full_extent / count, min_gap)


def _adaptive_offsets(mesh: trimesh.Trimesh, family: Family,
                      uniform: list[float], min_gap: float,
                      factor: float) -> list[float]:
    """Adaptive plane positions.

    Quantiles of the surface distribution along the family normal: every
    plate then carries a similar share of surface area, so planes crowd
    together where the surface is strongly curved and spread out where it
    is flat. Positions are mirrored around the centre, so symmetric
    bodies keep symmetric grids. `factor` blends towards the uniform grid
    (0 = uniform, 1 = fully adaptive). Planes closer to their neighbour
    than `min_gap` are dropped from the outside in, so the dense
    curvature zones keep their planes."""
    count = len(uniform)
    pts = mesh.sample(ADAPTIVE_SAMPLES, seed=ADAPTIVE_SEED)
    s_vals = (pts - family.centre) @ family.normal
    levels = [(i + 0.5) / count for i in range(count)]
    quantiles = np.quantile(s_vals, levels)
    # Enforce exact symmetry against sampling noise: pair each quantile
    # with its mirror and average.
    quantiles = np.array(sorted(0.5 * (a - b) for a, b
                                in zip(quantiles, reversed(quantiles))))
    blended = (1.0 - factor) * np.array(uniform) + factor * quantiles
    # Drop planes that would merge their crossing slots.
    kept: list[float] = []
    for p in sorted(blended, reverse=True):
        if kept and (kept[-1] - p) < min_gap:
            continue
        kept.append(p)
    return sorted(kept)


# ---------------------------------------------------------------------------
# Cross sections
# ---------------------------------------------------------------------------

def _section_polygons(mesh: trimesh.Trimesh, family: Family,
                      s: float) -> list[Polygon]:
    """Cross-section of the mesh with one plane of `family`, returned as
    polygons in the family's own (u, v) frame (consistent across all its
    planes). Interiors (e.g. cavities) are preserved."""
    origin = family.origin(s)
    section = mesh.section(plane_origin=origin, plane_normal=family.normal)
    if section is None:
        return []
    try:
        res = section.to_2D()
        planar, to_3d = res[0], res[1]
    except AttributeError:
        res = section.to_planar()
        planar, to_3d = res[0], res[1]
    try:
        closed = planar.polygons_full
    except ModuleNotFoundError as exc:
        # trimesh raises this manually, so exc.name may be unset - fall
        # back to parsing the message ("No module named 'xyz'").
        m = re.search(r"No module named '([^']+)'", str(exc))
        mod = m.group(1) if m else (getattr(exc, "name", None) or "rtree")
        raise SystemExit(
            _("trimesh needs the missing module '{mod}' for polygon "
              "handling - install it with: pip install {mod}").format(
                  mod=mod))

    # Linear map from the section's local 2D frame to 3D (see the comment
    # in slicer.slice_layers - these frames jump between planes).
    rot = np.array(to_3d[0:3, 0:3])
    shift = np.array(to_3d[0:3, 3])

    def ring_to_frame(coords) -> np.ndarray:
        flat = np.asarray(coords, dtype=float)[:, 0:2]
        pts3 = np.column_stack([flat, np.zeros(len(flat))]) @ rot.T + shift
        return family.to_plane_2d(pts3, s)

    polys: list[Polygon] = []
    for polygon in closed:
        exterior = ring_to_frame(polygon.exterior.coords)
        interiors = [ring_to_frame(r.coords) for r in polygon.interiors]
        poly = Polygon(exterior, interiors)
        if not poly.is_valid:
            poly = make_valid(poly)
        if isinstance(poly, Polygon) and poly.area > 0:
            polys.append(slicer.orient(poly, 1.0))
    return polys


# ---------------------------------------------------------------------------
# Slots at the crossings
# ---------------------------------------------------------------------------

def _clip_line_by_polygon(p0: np.ndarray, direction: np.ndarray,
                          family: Family, s: float,
                          poly: Polygon) -> list[tuple[np.ndarray, np.ndarray]]:
    """Clip the 3D line (p0, direction) to the parts covered by `poly`.

    The line is expressed in `family`'s plane frame, where `poly` lives
    flat: intersecting the line with the polygon there yields the exact
    segments where the crossing passes through the plate's material.
    Returns (start, end) 3D point pairs for every covered segment."""
    # Two far-away line samples, mapped into the family's 2D frame. The
    # line extends BOTH ways from p0 (p0 may sit anywhere relative to the
    # polygon), far enough to cross the polygon entirely: the polygon's
    # diagonal bounds length plus the distance from p0 to the polygon
    # centre, with margin.
    minx, miny, maxx, maxy = poly.exterior.bounds
    reach = (math.hypot(maxx - minx, maxy - miny) + 10.0
             + float(np.linalg.norm(
                 family.to_plane_2d(p0[None, :], s)[0]
                 - np.array([(minx + maxx) / 2.0, (miny + maxy) / 2.0]))))
    p0_2d = family.to_plane_2d(p0[None, :], s)[0]
    dir_2d = family.to_plane_2d((p0 + direction)[None, :], s)[0] - p0_2d
    dir_norm = float(np.linalg.norm(dir_2d))
    if dir_norm < 1e-12:
        return []
    dir_2d /= dir_norm
    line2 = LineString([p0_2d - reach * dir_2d, p0_2d + reach * dir_2d])
    covered = line2.intersection(poly)
    if covered.is_empty:
        return []
    geoms = covered.geoms if hasattr(covered, "geoms") else [covered]
    segments = []
    for g in geoms:
        if not isinstance(g, LineString) or g.length < 1e-9:
            continue
        a2, b2 = np.asarray(g.coords[0]), np.asarray(g.coords[-1])
        segments.append((family.from_plane_2d(a2[None, :], s)[0],
                         family.from_plane_2d(b2[None, :], s)[0]))
    return segments


def _crossing_line(fa: Family, sa: float,
                   fb: Family, sb: float) -> tuple[np.ndarray, np.ndarray] | None:
    """Intersection line of the two family planes (p0, unit direction).

    Solves p0.na = centre_a + sa and p0.nb = centre_b + sb for a point on
    the line (the free component along the line direction is irrelevant).
    Returns None for (nearly) parallel planes."""
    d12 = float(fa.normal @ fb.normal)
    denom = 1.0 - d12 * d12
    if abs(denom) < 1e-9:
        return None
    na, nb = fa.normal, fb.normal
    a = float(fa.centre @ na) + sa
    b = float(fb.centre @ nb) + sb
    p0 = (a * (nb - d12 * na) + b * (na - d12 * nb)) / denom
    line3 = np.cross(na, nb)
    norm = np.linalg.norm(line3)
    if norm < 1e-12:
        return None
    return p0, line3 / norm


def _crossing_slots(fa: Family, sa: float, poly_b: Polygon,
                    fb: Family, sb: float, slot_width: float) -> list[Polygon]:
    """Slot bands to cut into plate A where plate B's material crosses.

    The two planes intersect in a straight line. In plate A's frame the
    slot is a band of `slot_width` around that line, limited to the parts
    of the line where B actually has material. B's coverage is evaluated
    in B's own plane frame (where B's polygon is flat) - mapping B's whole
    polygon into A's frame would collapse it to a line, because the two
    planes are (nearly) perpendicular. The intersection line itself lies
    exactly in both planes, so clipping it in B's frame and mapping the
    clipped segments into A's frame is geometrically exact.
    Returns the slot polygons - possibly several, e.g. where the line
    enters and leaves a non-convex plate more than once."""
    crossing = _crossing_line(fa, sa, fb, sb)
    if crossing is None:
        return []  # parallel planes never cross
    p0, line3 = crossing
    # Where does the line cross B's material? Clip in B's frame, where B's
    # polygon is a flat 2D shape.
    segments = _clip_line_by_polygon(p0, line3, fb, sb, poly_b)
    if not segments:
        return []
    # The line direction in A's 2D frame (unit length - line3 is unit and
    # lies fully in A's plane, so the projection preserves its length).
    dir_2d = np.array([line3 @ fa.u, line3 @ fa.v])
    dir_norm = np.linalg.norm(dir_2d)
    if dir_norm < 1e-12:
        return []
    dir_2d /= dir_norm
    slots: list[Polygon] = []
    for start3, end3 in segments:
        # Segment endpoints back into A's 2D frame; the flat-capped buffer
        # around the segment is the slot band (ends exactly where B's
        # material ends). The band is later trimmed to A's profile by the
        # difference in _finish_plate, so any overshoot beyond A is fine.
        start2 = fa.to_plane_2d(start3[None, :], sa)[0]
        end2 = fa.to_plane_2d(end3[None, :], sa)[0]
        # Extend both ends by the overshoot so a slot whose end coincides
        # with the plate edge cuts through cleanly instead of pinching
        # (see SLOT_END_OVERSHOOT).
        seg_dir = end2 - start2
        seg_len = float(np.linalg.norm(seg_dir))
        if seg_len < 1e-9:
            continue
        seg_dir /= seg_len
        start2 = start2 - seg_dir * SLOT_END_OVERSHOOT
        end2 = end2 + seg_dir * SLOT_END_OVERSHOOT
        if float(np.linalg.norm(end2 - start2)) < 1e-9:
            continue
        band = LineString([start2, end2]).buffer(
            slot_width / 2.0, cap_style=2, join_style=2)
        if band.is_empty:
            continue
        geoms = band.geoms if hasattr(band, "geoms") else [band]
        slots.extend(g for g in geoms
                     if isinstance(g, Polygon) and g.area > 1e-9)
    return slots


# ---------------------------------------------------------------------------
# Kerf-compensated finished plates
# ---------------------------------------------------------------------------

def _finish_plate(profile: Polygon, slots: list[Polygon],
                  kerf: float) -> list[Polygon]:
    """Apply the slots and the kerf compensation to one plate profile.

    The outer contour grows by kerf/2 (the beam eats half a kerf into the
    material) and every void - slot bands as well as cavity holes - grows
    by kerf/2 too, so the physical cut keeps the nominal dimensions."""
    exterior = Polygon(profile.exterior.coords)
    # Cavity holes of the profile are voids as well.
    voids = [Polygon(r.coords) for r in profile.interiors] + list(slots)
    if kerf > 0:
        exterior = exterior.buffer(kerf / 2.0, join_style=2)
        voids = [v.buffer(kerf / 2.0, join_style=2) for v in voids]
    result = exterior
    if voids:
        voids = [v if v.is_valid else make_valid(v) for v in voids]
        voids = [v for v in voids if not v.is_empty]
        if voids:
            result = exterior.difference(unary_union(voids))
    if result.is_empty:
        return []
    if not result.is_valid:
        result = make_valid(result)
    geoms = result.geoms if hasattr(result, "geoms") else [result]
    return [slicer.orient(g, 1.0) for g in geoms
            if isinstance(g, Polygon) and g.area > 1e-9]


# ---------------------------------------------------------------------------
# CLI parameter helpers
# ---------------------------------------------------------------------------

def _parse_spacing(text: str) -> list[float]:
    """'auto' -> []; '25' -> [25, 25]; '20,30' -> [20, 30]."""
    if text.strip().lower() == "auto":
        return []
    try:
        values = [float(v) for v in text.split(",")]
    except ValueError:
        raise SystemExit(
            _("--interlock-spacing expects 'auto', one spacing like '25' "
              "or two comma-separated spacings like '20,30'."))
    if len(values) == 1:
        values = values * 2
    if len(values) != 2 or any(v <= 0 for v in values):
        raise SystemExit(
            _("--interlock-spacing expects 'auto', one spacing like '25' "
              "or two comma-separated spacings like '20,30'."))
    return values


def _parse_tilts(text: str) -> list[float]:
    """'0,0' -> [0.0, 0.0]; '10,-15' -> [10.0, -15.0]."""
    try:
        tilts = [float(v) for v in text.split(",")]
    except ValueError:
        tilts = []
    if len(tilts) != 2 or any(abs(v) > 75 for v in tilts):
        raise SystemExit(
            _("--interlock-tilt expects two angles in [-75, 75], e.g. "
              "'0,0' or '10,-15'."))
    return tilts


# ---------------------------------------------------------------------------
# Plan: the pure geometry pipeline (families, spacing, sections, slots)
# ---------------------------------------------------------------------------

@dataclasses.dataclass
class PlatePlan:
    """One planned plate: its family, plane offset, raw cross-section
    profile and the slot bands cut where the other family's plates cross
    it. The profile is still un-kerfed; _finish_plate applies the slots
    and the kerf compensation and yields the final cut components."""

    family: Family
    offset: float
    profile: Polygon
    slots: list[Polygon]


@dataclasses.dataclass
class InterlockPlan:
    """Complete interlock plan for one mesh: both plate families, the
    dihedral angle between them, the resulting slot width and every
    planned plate."""

    family_a: Family
    family_b: Family
    dihedral_deg: float
    slot_width: float
    spacing_desc: str
    plates: list[PlatePlan]


def build_plan(mesh: trimesh.Trimesh, thickness: float, angle_deg: float,
               tilts: list[float], spacing_text: str,
               adaptive_factor: float | None) -> InterlockPlan:
    """Compute families, plane offsets, cross sections and crossing slots.

    This is the pure geometry pipeline of the interlock mode, separated
    from the CLI layer so tests can recompute the exact plan of a run:
    `spacing_text` is the raw --interlock-spacing value ('auto' or mm
    values), `adaptive_factor` the --interlock-adaptive value (None or
    0..1). Prints the spacing/adaptive warnings to stderr."""
    t = thickness
    centre = mesh.bounds.mean(axis=0)
    family_a = Family("A", _family_normal(0.0, tilts[0]), centre)
    family_b = Family("B", _family_normal(angle_deg, tilts[1]), centre)

    dihedral = _dihedral_deg(family_a, family_b)
    sin_d = math.sin(math.radians(dihedral))
    if sin_d < 0.30:
        raise SystemExit(
            _("The effective angle between the plate families is "
              "{a:.1f} degrees - the slots would be {w:.1f} mm wide for "
              "{t:g} mm material. Increase --interlock-angle or reduce "
              "the tilts.").format(a=dihedral, w=t / sin_d, t=t))
    slot_width = t / sin_d + SLOT_CLEARANCE
    min_gap = slot_width + MIN_GAP_MARGIN

    # ---- plane spacing (explicit, auto or adaptive) ------------------------
    explicit_spacing = _parse_spacing(spacing_text)
    if explicit_spacing and adaptive_factor is not None:
        print(_("WARNING: --interlock-adaptive is ignored because "
                "--interlock-spacing was given explicitly."), file=sys.stderr)
        adaptive_factor = None
    half_a = _mesh_half_extent(mesh, family_a.normal, centre)
    half_b = _mesh_half_extent(mesh, family_b.normal, centre)
    if explicit_spacing:
        spacing_a, spacing_b = explicit_spacing
        spacing_desc = spacing_text
    else:
        spacing_a = _auto_spacing(2.0 * half_a, t, min_gap)
        spacing_b = _auto_spacing(2.0 * half_b, t, min_gap)
        spacing_desc = "auto"
    for fam, half, spacing in ((family_a, half_a, spacing_a),
                               (family_b, half_b, spacing_b)):
        if spacing < min_gap:
            print(_("WARNING: the {f} spacing of {s:g} mm is narrower "
                    "than the slot width ({w:.2f} mm) - adjacent slots "
                    "may merge and cut a plate in two.").format(
                        f=fam.name, s=spacing, w=slot_width),
                  file=sys.stderr)
        fam.offsets = _uniform_offsets(2.0 * half, spacing)
    if adaptive_factor is not None:
        factor = max(0.0, min(1.0, adaptive_factor))
        if factor == 0.0:
            print(_("WARNING: --interlock-adaptive 0 has no effect."),
                  file=sys.stderr)
        for fam in (family_a, family_b):
            fam.offsets = _adaptive_offsets(mesh, fam, fam.offsets,
                                            min_gap, factor)

    # ---- cross sections ------------------------------------------------------
    min_area = max(MIN_PLATE_AREA_FLOOR,
                   MIN_PLATE_AREA_PER_T2 * t * t)
    profiles: list[tuple[Family, float, Polygon]] = []
    skipped = 0
    for fam in (family_a, family_b):
        for s in fam.offsets:
            for poly in _section_polygons(mesh, fam, s):
                if poly.area < min_area:
                    skipped += 1
                    continue
                profiles.append((fam, s, poly))
    if skipped:
        print(_("Note: {n} tiny cross-section piece(s) below {a:.0f} mm^2 "
                "were skipped.").format(n=skipped, a=min_area),
              file=sys.stderr)
    if not profiles:
        raise SystemExit(
            _("No cross sections found - check --interlock-tilt and the "
              "model orientation."))

    # ---- crossings: compute the slot bands -----------------------------------
    plates: list[PlatePlan] = []
    for fam_self, s_self, profile in profiles:
        others = [(f, s, p) for (f, s, p) in profiles if f is not fam_self]
        slots: list[Polygon] = []
        for fam_other, s_other, profile_other in others:
            slots.extend(_crossing_slots(fam_self, s_self, profile_other,
                                         fam_other, s_other, slot_width))
        plates.append(PlatePlan(fam_self, s_self, profile, slots))
    return InterlockPlan(family_a, family_b, dihedral, slot_width,
                         spacing_desc, plates)


def finish_plates(plan: InterlockPlan, kerf: float) -> list[Part]:
    """Turn the planned plates into tagged, kerf-compensated cut parts.

    Every finished component gets a UNIQUE tag (A01, A01b, B02, ...): the
    tags identify the plates on the sheets and steer the assembly. One
    plane can contribute several profile entries (e.g. both walls of a
    hollow body) and each entry can finish into several components (slots
    cutting a wall in two), so the component counter persists across the
    whole plane and the letter suffix runs over all of them.

    Components smaller than MIN_COMPONENT_AREA are production debris -
    slivers squeezed between merged slot bands - and are dropped with a
    note (they cannot be cut or handled anyway)."""
    parts: list[Part] = []
    plane_number: dict[str, int] = {}
    comp_count: dict[tuple[str, float], int] = {}
    previous_key: tuple[str, float] | None = None
    dropped = 0
    for plate in plan.plates:
        fam, s = plate.family, plate.offset
        # Plates are visited in family order; number the planes 1-based
        # per family as they appear.
        key = (fam.name, round(s, 3))
        if key != previous_key:
            plane_number[fam.name] = plane_number.get(fam.name, 0) + 1
            previous_key = key
        components = _finish_plate(plate.profile, plate.slots, kerf)
        components.sort(key=lambda g: -g.area)
        for poly in components:
            if poly.area < MIN_COMPONENT_AREA:
                dropped += 1
                continue
            k = comp_count.get(key, 0)
            comp_count[key] = k + 1
            # Letter suffix a, b, c, ... per component (26+ components on
            # a single plane are unrealistic - the numeric fallback just
            # keeps the tag unique and parseable).
            if k == 0:
                suffix = ""
            elif k < 26:
                suffix = chr(ord('a') + k)
            else:
                suffix = f"x{k}"
            parts.append(Part(layer=plane_number[fam.name], z=0.0,
                              polygon=poly,
                              tag=f"{fam.name}{plane_number[fam.name]:02d}"
                                  f"{suffix}"))
    if dropped:
        print(_("Note: {n} uncuttable component(s) below {a:g} mm^2 were "
                "dropped.").format(n=dropped, a=MIN_COMPONENT_AREA),
              file=sys.stderr)
    return parts


# ---------------------------------------------------------------------------
# Main entry
# ---------------------------------------------------------------------------

def run(args) -> None:
    """Interlock pipeline, called from slicer.main() with parsed args."""
    _setup_lang(args.lang)

    # ---- validate the parameter combination -----------------------------
    if args.input is None:
        raise SystemExit(_("An input file is required for --interlock."))
    # --holes defaults to on for the stacking mode; only an *explicit* --holes
    # conflicts with --interlock (there are no registration holes to drill).
    for flag, value in (("--holes", args.holes is True),
                        ("--hole-position", args.hole_position),
                        ("--layers", args.layers),
                        ("--reconstruct", args.reconstruct)):
        if value:
            raise SystemExit(
                _("{flag} cannot be combined with --interlock.").format(
                    flag=flag))
    if args.top_label != "underside":
        raise SystemExit(
            _("--top-label cannot be combined with --interlock."))
    t = args.thickness
    if t <= 0:
        raise SystemExit(_("--thickness must be greater than 0."))

    angle = args.interlock_angle
    if not 15.0 <= angle <= 165.0:
        raise SystemExit(
            _("--interlock-angle must be between 15 and 165 degrees - "
              "the slots would get too wide otherwise."))
    tilts = _parse_tilts(args.interlock_tilt)
    for beta in tilts:
        if abs(beta) > 45:
            print(_("WARNING: a tilt of {b:g} degrees makes the profiles "
                    "much longer (about D / cos b) - check that they fit "
                    "on the sheet.").format(b=beta), file=sys.stderr)

    # ---- geometry: families, spacing, sections, crossing slots --------------
    mesh = load_mesh(args.input, args.scale, args.height)
    plan = build_plan(mesh, t, angle, tilts, args.interlock_spacing,
                      args.interlock_adaptive)
    slot_total = sum(len(p.slots) for p in plan.plates)

    # ---- finished parts with identification tags ------------------------------
    parts = finish_plates(plan, args.kerf)

    n_a = sum(1 for p in parts if p.tag.startswith("A"))
    n_b = len(parts) - n_a
    print(_("Interlock: {na} + {nb} plate(s), {c} crossing slot(s), slot "
            "width {w:.2f} mm (material {t:g} mm, families at {a:.1f} "
            "deg, tilts {ta:g}/{tb:g} deg, spacing {sp}).").format(
                na=n_a, nb=n_b, c=slot_total, w=plan.slot_width, t=t,
                a=angle, ta=tilts[0], tb=tilts[1], sp=plan.spacing_desc))
    for fam in (plan.family_a, plan.family_b):
        offsets = ", ".join(f"{s:.1f}" for s in fam.offsets)
        print(_("  family {f}: plane offsets {o} mm").format(
            f=fam.name, o=offsets))
    print(_("Assembly: cut all plates, then slide the B plates one by one "
            "into the A plates (the index order does not matter)."))

    # ---- labels (planned before nesting, in plate coordinates) ----------------
    # Interlock plates are identified by their tag (A01, B02, ...) - the
    # label text is the tag, and unlike stacked mode it stays visible on
    # the assembled model (assembly requires identifying the plates).
    # The plate's own polygon is passed as the "cover": the slot bands and
    # cavity holes are already removed from the polygon, so any spot the
    # label planner picks sits on solid material and survives the laser.
    if args.label:
        warn_outside: list = []
        for part in parts:
            part.label = plan_label(part.polygon, part, part.polygon,
                                    warn_outside, texts=[part.tag])
        if warn_outside:
            print(_("Note: {n} plate label(s) did not find a free spot "
                    "away from the slots - check the output.").format(
                        n=len(warn_outside)), file=sys.stderr)

    # ---- nesting + export -------------------------------------------------------
    args.output_dir.mkdir(parents=True, exist_ok=True)
    cut_color = normalize_color(args.cut_color, "--cut-color")
    label_color = normalize_color(args.label_color, "--label-color")

    if args.single_parts:
        for rank, part in enumerate(parts, 1):
            stem = args.output_dir / f"{part.tag}-{rank:03d}"
            if "dxf" in args.format:
                export_single_part_dxf(part, stem.with_suffix(".dxf"),
                                       args.label, cut_color, label_color,
                                       args.kerf)
            if "svg" in args.format:
                export_single_part_svg(part, stem.with_suffix(".svg"),
                                       args.label, cut_color, label_color,
                                       args.kerf)
        print(_("Wrote files for {n} part(s) to {d}/").format(
            n=len(parts), d=args.output_dir))
        return

    workers = args.workers or max(1, (os.cpu_count() or 2) - 2)
    if workers <= 1:
        sheets = [slicer.nest(parts, args.sheet_width, args.sheet_height,
                              args.margin, rotate=True)]
    else:
        sheets = nest_parallel(parts, args.sheet_width, args.sheet_height,
                               args.margin, workers)
    print(_("{n} cardboard sheet(s) of {w} x {h} mm").format(
        n=len(sheets), w=args.sheet_width, h=args.sheet_height))

    # Sheet file names list the plate tags they contain, mirroring the
    # stacked mode's layer tags.
    sheet_tags = []
    for sheet in sheets:
        tag = "+".join(p.part.tag for p in sheet.parts)
        if len(tag) > 200:
            tag = "+".join(p.part.tag for p in sheet.parts[:8]) + "+..."
        sheet_tags.append(tag)
    tag_counts = {tag: sheet_tags.count(tag) for tag in set(sheet_tags)}
    seen: dict[str, int] = {}
    for sheet, tag in zip(sheets, sheet_tags):
        n = seen.get(tag, 0) + 1
        seen[tag] = n
        stem = tag if tag_counts[tag] == 1 else f"{tag}_{n:02d}"
        if "dxf" in args.format:
            export_dxf(sheet, args.output_dir / f"{stem}.dxf", args.label,
                       cut_color, label_color, args.kerf)
        if "svg" in args.format:
            export_svg(sheet, args.output_dir / f"{stem}.svg",
                       args.sheet_width, args.sheet_height, args.label,
                       cut_color, label_color, args.kerf)
        print(_("  {stem}: {n} part(s)").format(stem=stem,
                                                n=len(sheet.parts)))
    print(_("Done: output in {d}/").format(d=args.output_dir))
