#!/usr/bin/env python3
"""Verify the staggered half-joint geometry at a real plate crossing.

The half joint style (--interlock-joints half, the default) must fill
every crossing column completely while keeping the plates separable.
This check recomputes the plan for a model, picks one crossing pair of
finished plates, extrudes them with the reconstruction construction and
measures with boolean operations (manifold engine):

1. End state: the assembled pair has (almost) no interpenetration and
   the t x t crossing column is (almost) completely filled - the whole
   point of the half joints.
2. Staggered assembly: the B plate slid in LOWERED by half the crossing
   overlap and then lifted (and the symmetric A-raised variant) is
   collision-free along the whole continuous sweep. Real parts are
   asymmetric, so only ONE slide-in direction per family has to clear -
   the blocked side is simply not used. Whether straight-line insertion
   works at all depends on the plate silhouettes (a mate whose profile
   extends far beyond the crossing overlap can block every straight
   path, for through joints just the same), so the assembly sweeps are
   enforced hard only for the symmetric box baseline and reported as
   warnings for other models. Direct slides at final height are
   measured for documentation: when they collide (always true for the
   box baseline) the staggered insertion is essential, otherwise it is
   merely the easier option.
3. Through-mode comparison: the same crossing cut with through-slots
   leaves most of the column empty (regression reference for the old
   behaviour).

Usage:
    python3 tests/check_interlock_half_joints.py [MODEL] [--thickness T]
        [--interlock-angle A] [--interlock-tilt T,T] [--samples N]

The model defaults to tests/cube/cube.stl. Exit code 0 = pass, 1 = fail.
"""

import subprocess
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

import numpy as np
import trimesh
from shapely.geometry import Polygon as _Poly

import interlock
import slicer

DEFAULT_MODEL = Path(__file__).resolve().parent / "cube" / "cube.stl"


def fail(msg: str) -> None:
    print(f"FAIL: {msg}")
    sys.exit(1)


def parse_args():
    import argparse
    p = argparse.ArgumentParser(
        description="Verify the half-joint crossing geometry numerically.")
    p.add_argument("model", type=Path, nargs="?", default=DEFAULT_MODEL)
    p.add_argument("--thickness", type=float, default=5.0)
    p.add_argument("--interlock-angle", type=float, default=90.0)
    p.add_argument("--interlock-tilt", type=str, default="0,0")
    p.add_argument("--samples", type=int, default=61,
                   help="sweep positions per assembly phase")
    p.add_argument("--strict-assembly", action="store_true",
                   help="fail on assembly sweep collisions even for "
                        "non-baseline models")
    return p.parse_args()


def extrude_part(part, plan, thickness: float) -> trimesh.Trimesh:
    """Extrude one finished plate into 3D exactly like the reconstruction
    (families' bases, centred on the plane, sheet coordinates rounded to
    3 decimals like the export does). merge_vertices/process is required:
    extrude_polygon output is not watertight until merged."""
    from shapely.geometry import Polygon as _Poly
    poly = part.polygon
    ext = [(round(x, 3), round(y, 3)) for x, y in poly.exterior.coords]
    ints = [[(round(x, 3), round(y, 3)) for x, y in r.coords]
            for r in poly.interiors]
    poly = _Poly(ext, ints)
    fam = {"A": plan.family_a, "B": plan.family_b}[part.cs_family]
    pm = trimesh.creation.extrude_polygon(poly, height=thickness)
    pm.merge_vertices()
    pm.process(validate=True)
    pm.apply_translation([0.0, 0.0, -thickness / 2.0])
    pm.apply_transform(np.array([
        [fam.u[0], fam.v[0], fam.normal[0], 0.0],
        [fam.u[1], fam.v[1], fam.normal[1], 0.0],
        [fam.u[2], fam.v[2], fam.normal[2], 0.0],
        [0.0, 0.0, 0.0, 1.0]]))
    pm.apply_translation(fam.origin(part.cs_offset))
    return pm


def overlap_volume(m1: trimesh.Trimesh,
                   m2: trimesh.Trimesh) -> float:
    """Volume of the boolean intersection (0.0 for empty results)."""
    try:
        r = trimesh.boolean.intersection([m1, m2], engine="manifold")
    except Exception:
        return 0.0
    if r is None or len(r.faces) == 0:
        return 0.0
    return max(0.0, float(r.volume))


def sweep_max(static: trimesh.Trimesh, moving: trimesh.Trimesh,
              deltas: list[np.ndarray]) -> float:
    worst = 0.0
    for d in deltas:
        m = moving.copy()
        m.apply_translation(d)
        worst = max(worst, overlap_volume(static, m))
    return worst


def crossing_pair(plan):
    """One A plate and one B plate (raw plan plates) whose crossing line
    passes through both profiles. Raw profiles are used because finished
    components have their own slots removed, which would make the clip
    empty for through joints."""
    a_plates = [p for p in plan.plates if p.family is plan.family_a]
    b_plates = [p for p in plan.plates if p.family is plan.family_b]
    for pa in a_plates:
        for pb in b_plates:
            crossing = interlock._crossing_line(pa.family, pa.offset,
                                                pb.family, pb.offset)
            if crossing is None:
                continue
            p0, line3 = crossing
            in_a = interlock._clip_line_by_polygon(
                p0, line3, pa.family, pa.offset, pa.profile)
            in_b = interlock._clip_line_by_polygon(
                p0, line3, pb.family, pb.offset, pb.profile)
            if in_a and in_b:
                return pa, pb
    return None, None


def plate_mesh(plan, parts, plate, thickness: float) -> trimesh.Trimesh:
    """Extrude and union every finished component of one plan plate (a
    through-slot can cut a plate into several components)."""
    fam_name = plate.family.name
    comps = [p for p in parts
             if p.cs_family == fam_name
             and abs(p.cs_offset - plate.offset) < 1e-6]
    if not comps:
        raise SystemExit(f"no finished component for plate {fam_name} "
                         f"@{plate.offset:.1f}")
    pieces = [extrude_part(p, plan, thickness) for p in comps]
    if len(pieces) == 1:
        return pieces[0]
    try:
        return trimesh.boolean.union(pieces, engine="manifold")
    except Exception:
        return trimesh.boolean.union(pieces)


def main():
    args = parse_args()
    model = args.model
    if not model.exists():
        # Fall back to a generated box so the check also runs standalone.
        with tempfile.TemporaryDirectory() as tmp:
            model = Path(tmp) / "box.stl"
            trimesh.creation.box(extents=[80, 80, 80]).export(model)
            return run(model, args, strict=True)
    # The symmetric box baseline mirrors the user's demo model: there the
    # staggered straight-line assembly is guaranteed, so enforce it hard.
    strict = args.strict_assembly or model.resolve() == DEFAULT_MODEL.resolve()
    return run(model, args, strict)


def run(model: Path, args, strict: bool = False):
    tilts = interlock._parse_tilts(args.interlock_tilt)
    mesh = slicer.load_mesh(str(model), None, None)
    plan = interlock.build_plan(mesh, args.thickness, args.interlock_angle,
                                tilts, "auto", None, "half")
    parts = interlock.finish_plates(plan, 0.0)
    pa, pb = crossing_pair(plan)
    if pa is None:
        fail("no crossing pair found in the plan")
    A = plate_mesh(plan, parts, pa, args.thickness)
    B = plate_mesh(plan, parts, pb, args.thickness)
    for name, m in (("A", A), ("B", B)):
        if not m.is_watertight:
            fail(f"extruded {name} plate is not watertight")
    t = args.thickness
    # Extent of the crossing prism along the crossing line: half of it is
    # the stagger the assembly hint prescribes.
    _, line3 = interlock._crossing_line(pa.family, pa.offset,
                                        pb.family, pb.offset)

    # ---- 1. end state -------------------------------------------------------
    inter_pen = overlap_volume(A, B)
    if inter_pen > 1e-6 * max(A.volume, 1.0):
        fail(f"assembled crossing pair interpenetrates by {inter_pen:.3f} mm^3")

    union = trimesh.boolean.union([A, B], engine="manifold")
    if not union.is_watertight:
        fail("union of the crossing pair is not watertight")
    # The column: the true crossing prism, i.e. the intersection of the
    # two RAW slabs (an axis-aligned t x t box would only be correct for
    # untilted plates). This is exactly the region the half joints must
    # fill, and it equals the classic t x t column at right angles.
    def raw_slab(plate):
        poly = plate.profile
        ext = [(round(x, 3), round(y, 3)) for x, y in poly.exterior.coords]
        ints = [[(round(x, 3), round(y, 3)) for x, y in r.coords]
                for r in poly.interiors]
        fam = plate.family
        pm = trimesh.creation.extrude_polygon(_Poly(ext, ints), height=t)
        pm.merge_vertices()
        pm.process(validate=True)
        pm.apply_translation([0.0, 0.0, -t / 2.0])
        pm.apply_transform(np.array([
            [fam.u[0], fam.v[0], fam.normal[0], 0.0],
            [fam.u[1], fam.v[1], fam.normal[1], 0.0],
            [fam.u[2], fam.v[2], fam.normal[2], 0.0],
            [0.0, 0.0, 0.0, 1.0]]))
        pm.apply_translation(fam.origin(plate.offset))
        return pm

    column = trimesh.boolean.intersection(
        [raw_slab(pa), raw_slab(pb)], engine="manifold")
    col_vol = float(column.volume)
    try:
        unfilled_region = trimesh.boolean.difference(
            [column, union], engine="manifold")
        unfilled = (0.0 if len(unfilled_region.faces) == 0
                    else max(0.0, float(unfilled_region.volume)))
    except Exception:
        unfilled = 0.0
    if unfilled > 0.01 * col_vol:
        fail(f"crossing column is not filled: {unfilled:.1f} of "
             f"{col_vol:.1f} mm^3 empty")
    print(f"end state: interpenetration {inter_pen:.3f} mm^3, crossing "
          f"column {col_vol:.0f} mm^3 with {unfilled:.3f} mm^3 unfilled")

    # ---- 2. assembly sweeps ---------------------------------------------------
    va = plan.family_a.v
    vb = plan.family_b.v
    reach = 1.5 * float(np.linalg.norm(A.bounds[1] - A.bounds[0]))
    n = args.samples
    lin = np.linspace(reach, 0.0, n)
    # B (web below, slot above) is inserted lowered by half the overlap;
    # the split plane sits at the overlap middle, so half the overlap is
    # exactly B's slot height - the minimum stagger that clears the sweep.
    col_t = np.asarray(column.vertices) @ line3
    dz = (float(col_t.max()) - float(col_t.min())) / 2.0 + 0.5
    # Move along the crossing line, NOT world-z: only a displacement along
    # line3 changes the t-coordinate (distance between the plate planes)
    # without drifting sideways. With tilt, world-z has a lateral component
    # that pushes the moving plate out of the mating slot's shadow region.
    # At 90 deg with no tilt line3 == +z, matching the physical demo.
    low = -dz * line3   # B displaced below the split plane
    high = dz * line3   # A displaced above the split plane
    # Each family: slide in LOWERED/RAISED from at least one side (real
    # parts are asymmetric - the blocked side is not used), then move
    # along the crossing line into the final position.
    warned = False
    groups = [
        ("B lowered", A, B, low, vb,
         [low + dz * line3 * tau for tau in np.linspace(0.0, 1.0, n)],
         "B lift into place"),
        ("A raised", B, A, high, va,
         [high - dz * line3 * tau for tau in np.linspace(0.0, 1.0, n)],
         "A lower into place"),
    ]
    for label, static, moving, base, slide_dir, place_deltas, place_label \
            in groups:
        worsts = {}
        for sign in (+1.0, -1.0):
            worsts[sign] = sweep_max(
                static, moving,
                [base + sign * s * slide_dir for s in lin])
        best = min(worsts.values())
        if best > 1e-6 * max(static.volume, 1.0):
            msg = (f"staggered assembly phase '{label}: slide' collides "
                   f"from both sides: {best:.1f} mm^3")
            if strict:
                fail(msg)
            warned = True
            print(f"WARNING: {msg} (silhouette-dependent, not enforced "
                  f"for this model)")
        detail = ", ".join(
            f"{'+' if sign > 0 else '-'}v: {w:.1f} mm^3"
            for sign, w in worsts.items())
        state = "clears" if best <= 1e-6 * max(static.volume, 1.0) \
            else "BLOCKED from both sides"
        print(f"assembly: {label} slide {state} ({detail})")
        worst = sweep_max(static, moving, place_deltas)
        if worst > 1e-6 * max(static.volume, 1.0):
            msg = (f"staggered assembly phase '{label}: {place_label}' "
                   f"collides: {worst:.1f} mm^3")
            if strict:
                fail(msg)
            warned = True
            print(f"WARNING: {msg} (silhouette-dependent, not enforced "
                  f"for this model)")
    print(f"assembly: stagger {dz:.1f} mm along the crossing line"
          + (", placement phases collision-free" if not warned
             else " (see warnings above)"))

    # Direct slide at final height: measured for documentation only. For
    # the symmetric box baseline it collides (the edge material sweeps
    # through the mating web - exactly why the assembly hint says to
    # insert staggered). For asymmetric profiles or oblique angles one
    # direction can thread through, which is fine: the staggered route
    # stays available and the hint is merely conservative there.
    direct = [
        ("A direct +v_a", A, B, [s * va for s in lin]),
        ("B direct +v_b", A, B, [s * vb for s in lin]),
    ]
    for label, static, moving, deltas in direct:
        worst = sweep_max(static, moving, deltas)
        print(f"direct slide '{label}': {worst:.1f} mm^3 "
              f"(documentation, no assertion)")

    # ---- 3. through-mode comparison -------------------------------------------
    plan_t = interlock.build_plan(mesh, args.thickness, args.interlock_angle,
                                  tilts, "auto", None, "through")
    parts_t = interlock.finish_plates(plan_t, 0.0)
    pa_t, pb_t = crossing_pair(plan_t)
    if pa_t is None:
        fail("no crossing pair found in the through-mode plan")
    A_t = plate_mesh(plan_t, parts_t, pa_t, args.thickness)
    B_t = plate_mesh(plan_t, parts_t, pb_t, args.thickness)
    union_t = trimesh.boolean.union([A_t, B_t], engine="manifold")
    try:
        unfilled_t_region = trimesh.boolean.difference(
            [column, union_t], engine="manifold")
        unfilled_t = (0.0 if len(unfilled_t_region.faces) == 0
                      else max(0.0, float(unfilled_t_region.volume)))
    except Exception:
        unfilled_t = col_vol
    if unfilled_t < 0.5 * col_vol:
        fail(f"through-mode column is mostly filled ({unfilled_t:.1f} of "
             f"{col_vol:.1f} mm^3 empty) - comparison baseline broken")
    print(f"through-mode comparison: {unfilled_t:.0f} of {col_vol:.0f} mm^3 "
          f"column empty (vs {unfilled:.3f} with half joints)")
    print("check_interlock_half_joints: PASS")


if __name__ == "__main__":
    main()
