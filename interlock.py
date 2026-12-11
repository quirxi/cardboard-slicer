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
always a straight line, so a slot is always a straight band - of width
t / sin(dihedral) at a right-angle crossing, and wider for oblique
crossings because the mating plate's footprint shears through the plate
(see the slot-width comment in build_plan).

Two joint styles exist (--interlock-joints):

* "through" - both plates get through-slots (the classic cross-lap
  joint). Simple, but each crossing leaves an empty t x t column where
  neither plate has material.
* "half" (default) - staggered half-depth slots: family A cuts its slot
  only through the LOWER half of the crossing column (its own web stays
  in the upper half), family B only through the UPPER half (its web
  stays below). Both halves are computed from the SAME split plane -
  the middle of the overlap of both plates' material along the crossing
  line - so A's web fills B's slot and vice versa and the crossing
  column is completely filled with flat face-to-face contact at the
  split plane. The plates are assembled staggered in height (see the
  assembly hint in run()).

Shared infrastructure (mesh loading, nesting, SVG/DXF export, colours)
comes from slicer; only the names imported below are shared and every
interlock-specific decision lives in this module.
"""

from __future__ import annotations

import dataclasses
import gettext
import json
import math
import os
import re
import sys
from pathlib import Path

import numpy as np
from shapely.affinity import rotate, translate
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
    # Solve {p.na = centre.na + sa, p.nb = centre.nb + sb} by ansatz
    # p0 = alpha na + beta nb (the component along the line is free):
    # alpha + d12 beta = a and d12 alpha + beta = b give
    # alpha = (a - d12 b) / denom, beta = (b - d12 a) / denom.
    a = float(fa.centre @ na) + sa
    b = float(fb.centre @ nb) + sb
    p0 = ((a - d12 * b) * na + (b - d12 * a) * nb) / denom
    line3 = np.cross(na, nb)
    norm = np.linalg.norm(line3)
    if norm < 1e-12:
        return None
    return p0, line3 / norm


def _slot_band_width(thickness: float, dihedral_deg: float) -> float:
    """Width of ONE slot band (one slice through the material).

    The mating plate crosses the plate plane at the dihedral angle, so
    its footprint inside a single slice of the plate is a band of width
    t / sin(dihedral). At 90 degrees this is exactly the material
    thickness."""
    return thickness / math.sin(math.radians(dihedral_deg)) + SLOT_CLEARANCE


def _line_parameter_intervals(segments: list[tuple[np.ndarray, np.ndarray]],
                              p0: np.ndarray,
                              line3: np.ndarray) -> list[tuple[float, float]]:
    """Convert clipped 3D line segments into (t0, t1) intervals along the
    line (p0, line3), with t0 <= t1."""
    intervals = []
    for s3, e3 in segments:
        t0 = float((s3 - p0) @ line3)
        t1 = float((e3 - p0) @ line3)
        if abs(t1 - t0) > 1e-9:
            intervals.append((min(t0, t1), max(t0, t1)))
    return intervals


def _interval_overlap(intervals_a: list[tuple[float, float]],
                      intervals_b: list[tuple[float, float]],
                      ) -> list[tuple[float, float]]:
    """Parameter intervals covered by BOTH interval sets (may be empty)."""
    overlaps = []
    for a0, a1 in intervals_a:
        for b0, b1 in intervals_b:
            lo, hi = max(a0, b0), min(a1, b1)
            if hi - lo > 1e-9:
                overlaps.append((lo, hi))
    return overlaps


def _crossing_slots(fa: Family, sa: float, poly_self: Polygon,
                    poly_b: Polygon,
                    fb: Family, sb: float, band_width: float,
                    thickness: float,
                    joints: str = "half") -> list[Polygon]:
    """Dispatcher for the two joint styles; see _through_slots and
    _half_slots. `poly_self` is this plate's own profile (only needed
    for half joints, to find the shared split plane)."""
    if joints == "half":
        return _half_slots(fa, sa, poly_self, poly_b, fb, sb,
                           band_width, thickness)
    return _through_slots(fa, sa, poly_b, fb, sb, band_width, thickness)


def _through_slots(fa: Family, sa: float, poly_b: Polygon,
                   fb: Family, sb: float, band_width: float,
                   thickness: float) -> list[Polygon]:
    """Through-slots: slot polygons to cut into plate A where plate B's
    material crosses, through A's full material depth.

    The opening must let B's oblique plate pass through A's full
    thickness. B's footprint inside A shears with the depth: at material
    depth zeta along A's normal the band centre sits on the intersection
    line of A's plane at offset sa + zeta with B's MID-plane, and its
    centre shifts by -zeta * cos(d) / sin(d). The exact opening is
    therefore the union of parallel bands over zeta in [-t/2, t/2] -
    three sample depths (bottom, middle, top) cover it, because every
    quantity involved is linear in zeta, so the intermediate bands lie
    inside the union of the extreme ones. Clipping each band's centre
    line against B's polygon in B's own frame (where B is flat) is
    geometrically exact and handles the sheared end caps automatically.
    Returns the slot polygons - possibly several per depth, e.g. where a
    line enters and leaves a non-convex plate more than once."""
    slots: list[Polygon] = []
    for zeta in (-thickness / 2.0, 0.0, thickness / 2.0):
        crossing = _crossing_line(fa, sa + zeta, fb, sb)
        if crossing is None:
            return []  # parallel planes never cross
        p0, line3 = crossing
        # Where does the line cross B's material? Clip in B's frame, where
        # B's polygon is a flat 2D shape.
        segments = _clip_line_by_polygon(p0, line3, fb, sb, poly_b)
        if not segments:
            continue
        # The line direction in A's 2D frame (unit length - line3 is unit
        # and lies fully in A's plane, so the projection preserves its
        # length).
        dir_2d = np.array([line3 @ fa.u, line3 @ fa.v])
        dir_norm = np.linalg.norm(dir_2d)
        if dir_norm < 1e-12:
            continue
        dir_2d /= dir_norm
        for start3, end3 in segments:
            # Segment endpoints back into A's 2D frame; the flat-capped
            # buffer around the segment is the slot band (ends exactly
            # where B's material ends). The band is later trimmed to A's
            # profile by the difference in _finish_plate, so any overshoot
            # beyond A is fine.
            start2 = fa.to_plane_2d(start3[None, :], sa)[0]
            end2 = fa.to_plane_2d(end3[None, :], sa)[0]
            # Extend both ends by the overshoot so a slot whose end
            # coincides with the plate edge cuts through cleanly instead
            # of pinching (see SLOT_END_OVERSHOOT).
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
                band_width / 2.0, cap_style=2, join_style=2)
            if band.is_empty:
                continue
            geoms = band.geoms if hasattr(band, "geoms") else [band]
            slots.extend(g for g in geoms
                         if isinstance(g, Polygon) and g.area > 1e-9)
    return slots


def _half_slots(fa: Family, sa: float, poly_self: Polygon, poly_b: Polygon,
                fb: Family, sb: float, band_width: float,
                thickness: float) -> list[Polygon]:
    """Staggered half-depth slots (the user's demo breakthrough).

    Instead of cutting both plates through their whole depth at a
    crossing (which leaves an empty t x t column), each plate yields in
    only ONE half of the column: family A's slot is clamped to the LOWER
    half (its own web stays above), family B's slot to the UPPER half
    (its web stays below). The split surface is the plane through the
    middle of the OVERLAP of both plates' material along the crossing
    line, perpendicular to that line, computed from the mid-depth
    (zeta = 0) crossing line clipped against BOTH polygons in their own
    flat frames. Both plates run this identical, symmetric computation,
    so both clamp at the exact same 3D plane: A's web fills B's slot,
    B's web fills A's slot, and the two webs touch face-to-face at the
    split plane. The result is a completely filled crossing column with
    zero interpenetration.

    Per sampled depth band the band segment (clipped against the other
    plate's material, as in the through style) is clamped by its
    parameter along the crossing line: the zeta shift of the band's
    centre line is perpendicular to the line, so the split parameter is
    the SAME for all three bands and the clamp cuts every band exactly
    on the shared split plane. The clamped end gets no overshoot (the
    mating web must meet it cleanly); the remaining outer end(s) get
    the usual SLOT_END_OVERSHOOT so the slot cuts through cleanly where
    the other plate's material ends.

    A band segment that lies entirely in the half this plate keeps is
    simply dropped: above the split plane family B always yields to A
    and below it A always yields to B, so the two plates can never
    collide inside a crossing, no matter how the clips shear with depth.
    For several disjoint overlap intervals (non-convex plates) the
    overall extent is split once - still collision-free and separable.
    """
    keep_low_t = fa.name == "A"  # A yields below the split, B above
    # ---- shared split plane from the mid-depth crossing line ---------------
    # Canonical line direction (A's normal crossed into B's) so BOTH
    # plates parameterise the line identically - calling _crossing_line
    # with the arguments swapped would negate the direction and make B
    # clamp at the wrong end.
    a_first = fa.name == "A"
    if a_first:
        mid = _crossing_line(fa, sa, fb, sb)
    else:
        mid = _crossing_line(fb, sb, fa, sa)
    if mid is None:
        return []  # parallel planes never cross
    p0_mid, line3_mid = mid
    # The clips themselves are family-local: poly_self lives in the
    # plate's own frame (fa, sa), poly_b in the other plate's frame
    # (fb, sb) - only the line direction is canonicalised above.
    self_iv = _line_parameter_intervals(
        _clip_line_by_polygon(p0_mid, line3_mid, fa, sa, poly_self),
        p0_mid, line3_mid)
    other_iv = _line_parameter_intervals(
        _clip_line_by_polygon(p0_mid, line3_mid, fb, sb, poly_b),
        p0_mid, line3_mid)
    overlaps = _interval_overlap(self_iv, other_iv)
    if not overlaps:
        # The plates barely graze each other at mid depth - there is no
        # column to split, so fall back to a through slot to keep the
        # weave separable.
        return _through_slots(fa, sa, poly_b, fb, sb, band_width, thickness)
    lo = min(o[0] for o in overlaps)
    hi = max(o[1] for o in overlaps)
    # The split parameter along the crossing line. The zeta shift of the
    # band centre lines is perpendicular to the line (it lies in the
    # span of the two plane normals), so this parameter marks the split
    # plane for EVERY depth band, in both families' computations.
    t_split = (lo + hi) / 2.0

    slots: list[Polygon] = []
    for zeta in (-thickness / 2.0, 0.0, thickness / 2.0):
        if a_first:
            crossing = _crossing_line(fa, sa + zeta, fb, sb)
        else:
            crossing = _crossing_line(fb, sb + zeta, fa, sa)
        if crossing is None:
            return []  # parallel planes never cross
        p0, line3 = crossing
        # Where does the band cross the OTHER plate's material? (The
        # band is trimmed to this plate's own profile by the difference
        # in _finish_plate, as in the through style.)
        segments = _clip_line_by_polygon(p0, line3, fb, sb, poly_b)
        for start3, end3 in segments:
            # Segment endpoints with their line parameters, ordered so
            # that t0 <= t1.
            t0 = float((start3 - p0) @ line3)
            t1 = float((end3 - p0) @ line3)
            start2 = fa.to_plane_2d(start3[None, :], sa)[0]
            end2 = fa.to_plane_2d(end3[None, :], sa)[0]
            if t0 > t1:
                start2, end2 = end2, start2
                t0, t1 = t1, t0
            if t1 - t0 < 1e-9:
                continue
            # Clamp at the split plane: keep the t <= t_split part for A
            # and the t >= t_split part for B. `clamped` records which
            # endpoint was cut at the split (never overshoot that end).
            clamped = None
            if keep_low_t:
                if t0 >= t_split:
                    continue  # entirely in the half A keeps - B yields
                if t1 > t_split:
                    frac = (t_split - t0) / (t1 - t0)
                    end2 = start2 + frac * (end2 - start2)
                    t1 = t_split
                    clamped = "end"
            else:
                if t1 <= t_split:
                    continue  # entirely in the half B keeps - A yields
                if t0 < t_split:
                    frac = (t_split - t0) / (t1 - t0)
                    start2 = start2 + frac * (end2 - start2)
                    t0 = t_split
                    clamped = "start"
            # Extend only the OUTER end(s) by the overshoot so a slot
            # ending at the other plate's material boundary cuts through
            # cleanly (see SLOT_END_OVERSHOOT); the split-plane end was
            # clamped exactly above.
            seg_len = float(np.linalg.norm(end2 - start2))
            if seg_len < 1e-9:
                continue
            seg_dir = (end2 - start2) / seg_len
            if clamped == "end":
                start2 = start2 - seg_dir * SLOT_END_OVERSHOOT
            elif clamped == "start":
                end2 = end2 + seg_dir * SLOT_END_OVERSHOOT
            else:
                # Whole segment on the outer side of the split: both
                # ends are outer ends.
                start2 = start2 - seg_dir * SLOT_END_OVERSHOOT
                end2 = end2 + seg_dir * SLOT_END_OVERSHOOT
            band = LineString([start2, end2]).buffer(
                band_width / 2.0, cap_style=2, join_style=2)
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
    planned plate. `centre` is the bounds centre of the input mesh -
    the anchor point of every family frame and part of the reconstruction
    metadata written to the sheets."""

    family_a: Family
    family_b: Family
    dihedral_deg: float
    slot_width: float
    spacing_desc: str
    joints: str
    plates: list[PlatePlan]
    centre: np.ndarray


def build_plan(mesh: trimesh.Trimesh, thickness: float, angle_deg: float,
               tilts: list[float], spacing_text: str,
               adaptive_factor: float | None,
               joints: str = "half") -> InterlockPlan:
    """Compute families, plane offsets, cross sections and crossing slots.

    This is the pure geometry pipeline of the interlock mode, separated
    from the CLI layer so tests can recompute the exact plan of a run:
    `spacing_text` is the raw --interlock-spacing value ('auto' or mm
    values), `adaptive_factor` the --interlock-adaptive value (None or
    0..1) and `joints` the joint style ('half' - the default, staggered
    half-depth slots - or 'through'). Prints the spacing/adaptive
    warnings to stderr."""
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
              "the tilts.").format(a=dihedral,
                                    w=t * (1 + abs(math.cos(
                                        math.radians(dihedral)))) / sin_d,
                                    t=t))
    # Slot geometry: each individual band through the material is
    # t / sin(dihedral) wide, but the mating plate's footprint SHEARS
    # through the plate at oblique angles, so the full opening - the
    # union of the bands over the material depth - is wider:
    # t * (1 + |cos d|) / sin(d) (exactly t at a 90-degree crossing).
    # _crossing_slots builds that opening as the union of three sampled
    # bands; `slot_width` below is the effective opening width, used for
    # the spacing guards and the summary output.
    band_width = _slot_band_width(t, dihedral)
    slot_width = (t * (1.0 + abs(math.cos(math.radians(dihedral)))) / sin_d
                  + SLOT_CLEARANCE)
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
            slots.extend(_crossing_slots(fam_self, s_self, profile,
                                         profile_other,
                                         fam_other, s_other, band_width, t,
                                         joints))
        plates.append(PlatePlan(fam_self, s_self, profile, slots))
    return InterlockPlan(family_a, family_b, dihedral, slot_width,
                         spacing_desc, joints, plates, centre)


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
                                  f"{suffix}",
                              cs_family=fam.name, cs_offset=s))
    if dropped:
        print(_("Note: {n} uncuttable component(s) below {a:g} mm^2 were "
                "dropped.").format(n=dropped, a=MIN_COMPONENT_AREA),
              file=sys.stderr)
    return parts


# ---------------------------------------------------------------------------
# Main entry
# ---------------------------------------------------------------------------

def reconstruct_run(args, model_out: Path, meta: dict) -> None:
    """Rebuild the 3D model from interlock sheets (called from slicer.main
    when --reconstruct finds interlock metadata in the sheet directory).

    Every plate carries its reconstruction metadata on the sheet (data-cs
    attribute / DXF XDATA): tag, family, plane offset and the exact sheet
    placement. The global plan (mode, thickness, angle, tilts, centre)
    comes from `meta` - the sheet metadata read by slicer._read_sheet_meta.
    All parameters are taken from the metadata; the sheets alone are the
    single source of truth, so no mesh and no CLI overrides are needed.

    The model is rebuilt in the ORIGINAL mesh frame: the family normals
    are reconstructed from the same deterministic rule build_plan used
    (azimuth 0 for family A, --interlock-angle for family B, bounds centre
    as anchor), so no canonical re-orientation is applied."""
    # This entry point is reached from slicer.main() without passing
    # through run(), so install the translator here as well.
    _setup_lang(args.lang)
    slicer._check_triangulation_engine()

    # ---- read the sheets (SVG preferred, like the stacked reconstruction) ---
    svgs = sorted(args.reconstruct.glob("*.svg"))
    dxfs = sorted(args.reconstruct.glob("*.dxf"))
    if svgs:
        paths = svgs
        parse = slicer.parse_sheet_svg
        if dxfs:
            print(_("Note: {n} DXF file(s) ignored \u2013 the SVG files are used.")
                  .format(n=len(dxfs)), file=sys.stderr)
    elif dxfs:
        paths = dxfs
        parse = slicer.parse_sheet_dxf
    else:
        raise SystemExit(
            _("No SVG or DXF files found in {d}.").format(d=args.reconstruct))

    # ---- collect the plates with their placement metadata -------------------
    plates = []           # (family_name, offset, rot, tx, ty, polygon, tag)
    no_meta = 0
    for p in paths:
        for poly, _label, _anchor, data in parse(p):
            if not data:
                no_meta += 1
                continue
            fields = data.split("|")
            if len(fields) != 6:
                no_meta += 1
                continue
            tag, fam_name, off_s, rot_s, tx_s, ty_s = fields
            try:
                plates.append((fam_name, float(off_s), float(rot_s),
                               float(tx_s), float(ty_s), poly, tag))
            except ValueError:
                no_meta += 1
    if not plates:
        raise SystemExit(
            _("No reconstruction metadata found in {d} \u2013 the sheets were "
              "not written by the interlock mode.").format(d=args.reconstruct))
    if no_meta:
        print(_("Note: {n} part(s) without reconstruction metadata were "
                "skipped.").format(n=no_meta), file=sys.stderr)

    # ---- cardboard thickness: --thickness wins, metadata is the fallback ----
    meta_t = float(meta["thickness"])
    if args.thickness is not None:
        t = float(args.thickness)
        print(_("Cardboard thickness {t:g} mm from --thickness "
                "(sheet metadata: {m:g} mm).").format(t=t, m=meta_t))
    else:
        t = meta_t
        print(_("Cardboard thickness {t:g} mm from the sheet metadata.")
              .format(t=t))

    # ---- rebuild the plane families exactly like build_plan ----------------
    # build_plan derives the family normals deterministically (azimuth 0
    # for A, `angle` for B, both anchored at the mesh bounds centre), so
    # the same rule reproduces the original frame bit for bit.
    centre = np.asarray(meta["centre"], dtype=float)
    tilts = [float(b) for b in meta["tilts"]]
    families = {
        "A": Family("A", _family_normal(0.0, tilts[0]), centre),
        "B": Family("B", _family_normal(float(meta["angle"]), tilts[1]),
                    centre),
    }

    # ---- back-transform every plate into its plane frame and extrude --------
    pieces = []
    skipped = 0
    for fam_name, offset, rot, tx, ty, poly, tag in plates:
        fam = families.get(fam_name)
        if fam is None:
            print(_("WARNING: unknown family '{f}' in the metadata of plate "
                    "{p} - plate skipped.").format(f=fam_name, p=tag),
                  file=sys.stderr)
            skipped += 1
            continue
        # Inverse of the sheet placement (rotate around the origin, then
        # translate): subtract the translation first, then rotate back.
        fpoly = rotate(translate(poly, -tx, -ty), -rot, origin=(0, 0))
        try:
            pm = trimesh.creation.extrude_polygon(fpoly, height=t)
        except Exception as exc:
            print(_("WARNING: could not extrude plate {p}: {e}").format(
                p=tag, e=exc), file=sys.stderr)
            skipped += 1
            continue
        # Centre the extrusion on its plane, then map the plane frame
        # (u, v) into 3D via the family basis and move it onto the plane.
        pm.apply_translation([0.0, 0.0, -t / 2.0])
        pm.apply_transform(np.array([
            [fam.u[0], fam.v[0], fam.normal[0], 0.0],
            [fam.u[1], fam.v[1], fam.normal[1], 0.0],
            [fam.u[2], fam.v[2], fam.normal[2], 0.0],
            [0.0, 0.0, 0.0, 1.0]]))
        pm.apply_translation(fam.origin(offset))
        pieces.append(pm)
    if not pieces:
        raise SystemExit(_("No plate could be extruded."))

    # ---- union into one watertight mesh --------------------------------------
    try:
        mesh = trimesh.boolean.union(pieces, engine="manifold")
    except Exception:
        mesh = trimesh.boolean.union(pieces)

    # ---- export ---------------------------------------------------------------
    ext = model_out.suffix.lower()
    if ext not in (".stl", ".obj", ".ply"):
        raise SystemExit(
            _("Unsupported model format '{e}' \u2013 use stl, obj or ply.").format(
                e=ext or model_out.name))
    model_out.parent.mkdir(parents=True, exist_ok=True)
    mesh.export(model_out)
    print(_("Reconstructed {n} plate(s) from {f} file(s).").format(
        n=len(pieces), f=len(paths)))
    print(_("Model: {w:.1f} x {d:.1f} x {h:.1f} mm written to {f}").format(
        w=mesh.bounds[1][0] - mesh.bounds[0][0],
        d=mesh.bounds[1][1] - mesh.bounds[0][1],
        h=mesh.bounds[1][2] - mesh.bounds[0][2],
        f=model_out))
    if meta.get("joints", "through") == "through":
        print(_("Note: the crossing slots leave small gaps where the plates "
                "intersect \u2013 the reconstructed volume is slightly smaller "
                "than the original."), file=sys.stderr)
    else:
        print(_("Note: the staggered half-slots fill the crossings \u2013 only "
                "thin clearance and kerf gaps remain where the plates "
                "meet."), file=sys.stderr)
    kerf = slicer._sheet_kerf(paths)
    if kerf > 0:
        print(
            _("Note: the contours are kerf-compensated \u2013 generate with "
              "--kerf 0 for a 1:1 comparison with the original mesh."),
            file=sys.stderr,
        )


def _part_data(tag: str, family: str, offset: float, rot: float,
               tx: float, ty: float) -> str:
    """Per-part reconstruction metadata string written to the sheets
    (data-cs attribute / DXF XDATA): tag, family, plane offset and the
    exact sheet placement (rotation + translation) that maps the plate's
    family-frame polygon onto the sheet contour."""
    return f"{tag}|{family}|{offset:.4f}|{rot:.4f}|{tx:.4f}|{ty:.4f}"


def _meta_json(plan: InterlockPlan, thickness: float, angle: float,
               tilts: list[float]) -> str:
    """Global reconstruction metadata: everything --reconstruct needs to
    rebuild the plane families without the input mesh. Field names are
    mirrored by interlock.reconstruct_run()."""
    return json.dumps({
        "mode": "interlock",
        "thickness": thickness,
        "angle": angle,
        "tilts": tilts,
        "joints": plan.joints,
        "centre": [float(c) for c in plan.centre],
    })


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
    joints = getattr(args, "interlock_joints", "half")
    mesh = load_mesh(args.input, args.scale, args.height)
    plan = build_plan(mesh, t, angle, tilts, args.interlock_spacing,
                      args.interlock_adaptive, joints)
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
    if joints == "half":
        print(_("Assembly: cut all plates, keep the A plates in place, then "
                "slide each B plate into the A plates lowered by about half "
                "the crossing overlap and lift it back to its final "
                "position \u2013 the staggered half-slots fill every crossing "
                "without glue."))
    else:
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

    # Reconstruction metadata: one global JSON blob (families, angle,
    # tilts, centre) plus a per-part string carrying the exact sheet
    # placement, so --reconstruct can map every nested contour back into
    # its plane frame.
    meta = _meta_json(plan, t, angle, tilts)

    if args.single_parts:
        for rank, part in enumerate(parts, 1):
            stem = args.output_dir / f"{part.tag}-{rank:03d}"
            # Single-part exports translate the part to the origin; the
            # callback receives the exact translation the exporter draws
            # with, so the recorded placement always matches the contour.
            # Default-arg binding pins `part` against the loop variable.
            def data_fn(dx, dy, p=part):
                return _part_data(p.tag, p.cs_family, p.cs_offset,
                                  0.0, dx, dy)
            if "dxf" in args.format:
                export_single_part_dxf(part, stem.with_suffix(".dxf"),
                                       args.label, cut_color, label_color,
                                       args.kerf, meta, data_fn)
            if "svg" in args.format:
                export_single_part_svg(part, stem.with_suffix(".svg"),
                                       args.label, cut_color, label_color,
                                       args.kerf, meta, data_fn)
        print(_("Wrote files for {n} part(s) to {d}/").format(
            n=len(parts), d=args.output_dir))
        return

    workers = args.workers or max(1, (os.cpu_count() or 2) - 2)
    if workers <= 1:
        sheets = slicer.nest(parts, args.sheet_width, args.sheet_height,
                             args.margin, rotate=True)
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
        # Per-part metadata for this sheet: the placement of every nested
        # contour (nesting rotation + translation of the placed part).
        sheet_data = [
            _part_data(p.part.tag, p.part.cs_family, p.part.cs_offset,
                       p.rot, p.x, p.y)
            for p in sheet.parts]
        if "dxf" in args.format:
            export_dxf(sheet, args.output_dir / f"{stem}.dxf", args.label,
                       cut_color, label_color, args.kerf, meta, sheet_data)
        if "svg" in args.format:
            export_svg(sheet, args.output_dir / f"{stem}.svg",
                       args.sheet_width, args.sheet_height, args.label,
                       cut_color, label_color, args.kerf, meta, sheet_data)
        print(_("  {stem}: {n} part(s)").format(stem=stem,
                                                n=len(sheet.parts)))
    print(_("Done: output in {d}/").format(d=args.output_dir))
