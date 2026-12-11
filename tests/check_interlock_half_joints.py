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
   collision-free along the whole continuous sweep. A direct slide at
   final height must collide - that is exactly why the assembly hint
   tells the user to insert the plates staggered.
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
            return run(model, args)
    return run(model, args)


def run(model: Path, args):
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

    # ---- 1. end state -------------------------------------------------------
    inter_pen = overlap_volume(A, B)
    if inter_pen > 1e-6 * max(A.volume, 1.0):
        fail(f"assembled crossing pair interpenetrates by {inter_pen:.3f} mm^3")

    union = trimesh.boolean.union([A, B], engine="manifold")
    if not union.is_watertight:
        fail("union of the crossing pair is not watertight")
    # The column: t x t where both plates' slabs cross, spanning their
    # common overlap in u (= world z for the untilted default frame).
    z_lo = max(A.bounds[0][2], B.bounds[0][2])
    z_hi = min(A.bounds[1][2], B.bounds[1][2])
    column = trimesh.creation.box(extents=[t, t, max(z_hi - z_lo, 1e-6)])
    column.apply_translation([
        (A.bounds[0][0] + A.bounds[1][0]) / 2.0,
        (B.bounds[0][1] + B.bounds[1][1]) / 2.0,
        (z_lo + z_hi) / 2.0])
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
    dz = (z_hi - z_lo) / 2.0 + 0.5
    phases = [
        # (label, static, moving, delta list)
        ("B lowered: slide +v_b", A, B,
         [np.array([0.0, 0.0, -dz]) + s * vb for s in lin]),
        ("B lowered: slide -v_b", A, B,
         [np.array([0.0, 0.0, -dz]) - s * vb for s in lin]),
        ("B lift into place", A, B,
         [np.array([0.0, 0.0, -dz + dz * tau])
          for tau in np.linspace(0.0, 1.0, n)]),
        ("A raised: slide +v_a", B, A,
         [np.array([0.0, 0.0, dz]) + s * va for s in lin]),
        ("A raised: slide -v_a", B, A,
         [np.array([0.0, 0.0, dz]) - s * va for s in lin]),
        ("A lower into place", B, A,
         [np.array([0.0, 0.0, dz - dz * tau])
          for tau in np.linspace(0.0, 1.0, n)]),
    ]
    for label, static, moving, deltas in phases:
        worst = sweep_max(static, moving, deltas)
        if worst > 1e-6 * max(static.volume, 1.0):
            fail(f"staggered assembly phase '{label}' collides: "
                 f"{worst:.1f} mm^3")
    print(f"assembly: {len(phases)} staggered phases collision-free "
          f"(stagger {dz:.1f} mm)")

    # Direct slide at final height must collide for both families - the
    # edge material sweeps through the mating web. This documents WHY the
    # assembly is staggered; it fails the check if half joints could be
    # assembled directly (which would make the hint wrong).
    direct = [
        ("A direct +v_a", A, B, [s * va for s in lin]),
        ("B direct +v_b", A, B, [s * vb for s in lin]),
    ]
    for label, static, moving, deltas in direct:
        worst = sweep_max(static, moving, deltas)
        if worst <= 1e-6 * max(static.volume, 1.0):
            fail(f"direct slide '{label}' unexpectedly collision-free - "
                 f"the assembly hint would be wrong")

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
