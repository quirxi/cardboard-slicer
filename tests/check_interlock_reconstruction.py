#!/usr/bin/env python3
"""Verify that an interlock export reconstructs into the right 3D model.

Unlike the stacked mode, an interlock reconstruction cannot be compared
surface-to-surface with the original mesh: the reconstruction is a grid
of thin plates, not a solid. Instead this check verifies the round trip
sheet -> --reconstruct against an independently recomputed plan:

1. Watertightness: the reconstructed mesh must be a closed solid (the
   boolean union of the extruded plates succeeds).
2. Volume: the reconstructed volume must match the sum of the finished
   plate areas times the material thickness (the crossing slots remove
   the material where the plates meet, so the extrusions do not overlap).
3. Extents: the reconstruction lives in the original mesh frame, so its
   bounds must lie inside the original bounds, and every extent must be
   within two plane spacings of the original (the outermost planes stay
   inside the model by up to one spacing, so the reconstruction can be
   slightly smaller - but never bigger, and never much smaller).

Usage:
    python3 tests/check_interlock_reconstruction.py MODEL \
        [--thickness 4] [--interlock-angle A] [--interlock-tilt T,T] \
        [--interlock-spacing auto|MM[,MM]] [--interlock-adaptive [FACTOR]] \
        [--interlock-joints half|through] \
        [--kerf K] [--sheet-width W] [--sheet-height H] [--margin M] \
        [--format svg|dxf] [--single-parts]

The model is exported and reconstructed by running slicer.py as a
subprocess (so the check exercises the real CLI end to end, in both
sheet formats and in --single-parts mode). Exit code 0 = pass, 1 = fail.
"""

import subprocess
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

import numpy as np
import shapely
import trimesh
from shapely.validation import make_valid

import slicer
import interlock

shapely_Polygon = shapely.geometry.Polygon


def fail(msg: str) -> None:
    print(f"FAIL: {msg}")
    sys.exit(1)


def parse_args():
    import argparse
    p = argparse.ArgumentParser(
        description="Check that an interlock export reconstructs into a "
                    "model consistent with a recomputed plan.")
    p.add_argument("model", type=Path, help="input mesh (STL/OBJ/PLY)")
    p.add_argument("--thickness", type=float, default=4.0)
    p.add_argument("--interlock-angle", type=float, default=90.0)
    p.add_argument("--interlock-tilt", type=str, default="0,0")
    p.add_argument("--interlock-spacing", type=str, default="auto")
    p.add_argument("--interlock-adaptive", type=float, nargs="?",
                   const=1.0, default=None)
    p.add_argument("--interlock-joints", type=str, default="half",
                   choices=["half", "through"])
    p.add_argument("--kerf", type=float, default=0.0)
    p.add_argument("--sheet-width", type=float, default=1200.0)
    p.add_argument("--sheet-height", type=float, default=600.0)
    p.add_argument("--margin", type=float, default=10.0)
    p.add_argument("--format", type=str, default="svg",
                   choices=["svg", "dxf"],
                   help="sheet format for the round trip (default: svg)")
    p.add_argument("--single-parts", action="store_true",
                   help="export one file per plate instead of sheets")
    p.add_argument("--output-dir", type=Path, default=None,
                   help="where to write the export (default: temp dir, "
                        "kept for inspection on failure)")
    return p.parse_args()


def _round_poly(poly, ndigits: int = 3):
    """Round a polygon's coordinates like the sheet export does (3
    decimals) - full float64 coordinates extrude into non-watertight
    meshes, while the rounded sheet contours do not."""
    from shapely.geometry import Polygon as _Poly
    ext = [(round(x, ndigits), round(y, ndigits))
           for x, y in poly.exterior.coords]
    ints = [[(round(x, ndigits), round(y, ndigits)) for x, y in r.coords]
            for r in poly.interiors]
    p = _Poly(ext, ints)
    return p if p.is_valid else make_valid(p)


def _replicated_mesh(plan, parts, thickness: float) -> trimesh.Trimesh:
    """Rebuild the expected model directly from the recomputed plan
    (independent of the exported sheets): extrude every finished plate
    polygon in its plane frame and map it onto its plane - the same
    construction the reconstruction uses, but fed from the plan instead
    of the parsed sheets. Degenerate polygons (plan slivers that would
    extrude into non-volumes) are repaired or skipped."""
    fams = {"A": plan.family_a, "B": plan.family_b}
    pieces = []
    for p in parts:
        fam = fams[p.cs_family]
        poly = p.polygon
        if not poly.is_valid:
            poly = make_valid(poly)
        poly = _round_poly(poly)
        polys = (poly.geoms if hasattr(poly, "geoms") else [poly])
        for g in polys:
            if not isinstance(g, shapely_Polygon) or g.is_empty:
                continue
            try:
                pm = trimesh.creation.extrude_polygon(g, height=thickness)
                if pm.volume <= 0:
                    continue
            except Exception:
                continue
            pm.apply_translation([0.0, 0.0, -thickness / 2.0])
            pm.apply_transform(np.array([
                [fam.u[0], fam.v[0], fam.normal[0], 0.0],
                [fam.u[1], fam.v[1], fam.normal[1], 0.0],
                [fam.u[2], fam.v[2], fam.normal[2], 0.0],
                [0.0, 0.0, 0.0, 1.0]]))
            pm.apply_translation(fam.origin(p.cs_offset))
            pieces.append(pm)
    try:
        return trimesh.boolean.union(pieces, engine="manifold")
    except Exception:
        return trimesh.boolean.union(pieces)


def main():
    args = parse_args()
    keep = args.output_dir is not None
    out_dir = args.output_dir or Path(
        tempfile.mkdtemp(prefix="check_interlock_recon_"))

    # ---- run the real CLI: interlock export ------------------------------
    cmd = [
        sys.executable, str(Path(__file__).resolve().parent.parent / "slicer.py"),
        str(args.model),
        "--thickness", str(args.thickness),
        "--interlock",
        "--interlock-angle", str(args.interlock_angle),
        "--interlock-tilt", args.interlock_tilt,
        "--interlock-spacing", args.interlock_spacing,
        "--interlock-joints", args.interlock_joints,
        "--kerf", str(args.kerf),
        "--output-dir", str(out_dir),
        "--sheet-width", str(args.sheet_width),
        "--sheet-height", str(args.sheet_height),
        "--margin", str(args.margin),
        "--format", args.format,
    ]
    if args.interlock_adaptive is not None:
        cmd += ["--interlock-adaptive", str(args.interlock_adaptive)]
    if args.single_parts:
        cmd += ["--single-parts"]
    proc = subprocess.run(cmd, capture_output=True, text=True)
    if proc.returncode != 0:
        print(proc.stdout)
        print(proc.stderr, file=sys.stderr)
        fail(f"slicer export exited with code {proc.returncode}")

    # ---- recompute the plan: expected volume and plate count -------------
    tilts = interlock._parse_tilts(args.interlock_tilt)
    mesh = slicer.load_mesh(args.model, None, None)
    plan = interlock.build_plan(mesh, args.thickness, args.interlock_angle,
                                tilts, args.interlock_spacing,
                                args.interlock_adaptive,
                                args.interlock_joints)
    expected_parts = interlock.finish_plates(plan, args.kerf)
    if not expected_parts:
        fail("recomputed plan has no plates")
    # The finished polygons already contain their crossing slots, so with
    # kerf 0 the extrusions do not overlap and the volumes simply add up.
    analytic_volume = (sum(p.polygon.area for p in expected_parts)
                       * args.thickness)
    # With kerf > 0 the kerf-compensated plates overlap at the crossings
    # (both slots are drawn narrower than the mating plate), so the union
    # volume is below the analytic sum - compare against a model rebuilt
    # directly from the plan instead.
    expected_mesh = _replicated_mesh(plan, expected_parts, args.thickness)
    expected_volume = float(expected_mesh.volume)

    # ---- run the real CLI: reconstruction ----------------------------------
    recon_cmd = [
        sys.executable, str(Path(__file__).resolve().parent.parent / "slicer.py"),
        "--reconstruct", str(out_dir),
        "--output-dir", str(out_dir),
    ]
    proc = subprocess.run(recon_cmd, capture_output=True, text=True)
    if proc.returncode != 0:
        print(proc.stdout)
        print(proc.stderr, file=sys.stderr)
        fail(f"slicer --reconstruct exited with code {proc.returncode}")

    # ---- audit the reconstructed mesh --------------------------------------
    recon_path = out_dir / "reconstructed.stl"
    if not recon_path.exists():
        fail(f"no reconstructed.stl written to {out_dir}")
    recon = trimesh.load(recon_path, force="mesh")
    if not recon.is_watertight:
        fail("reconstructed mesh is not watertight")

    vol_err = abs(recon.volume - expected_volume)
    if vol_err > 0.005 * expected_volume:
        fail(f"reconstructed volume {recon.volume:.0f} mm^3 differs from "
             f"the plan-rebuilt model's {expected_volume:.0f} mm^3 by "
             f"more than 0.5%")
    if args.kerf == 0:
        # With kerf 0 the plan-rebuilt model is exactly the sum of the
        # plate volumes - check the analytic identity as well.
        if abs(recon.volume - analytic_volume) > 0.03 * analytic_volume:
            fail(f"reconstructed volume {recon.volume:.0f} mm^3 differs "
                 f"from the analytic plate sum {analytic_volume:.0f} "
                 f"mm^3 by more than 3%")

    # Bounds: the reconstruction lives in the original mesh frame. Plates
    # are cut inside the model, but a plate extruded along its (possibly
    # tilted) normal sticks out of the original bounds by up to
    # (t/2) * |normal component| - allow exactly that plus rounding.
    lo, hi = mesh.bounds
    nrm = np.abs(np.vstack([plan.family_a.normal,
                            plan.family_b.normal])).max(axis=0)
    allowed = args.thickness / 2.0 * nrm + 1.0
    if ((recon.bounds[0] < lo - allowed).any()
            or (recon.bounds[1] > hi + allowed).any()):
        fail(f"reconstructed bounds {recon.bounds.tolist()} leave the "
             f"original bounds {mesh.bounds.tolist()} by more than "
             f"the plate half-thickness {allowed.tolist()}")
    # Extents: the outermost planes sit inside the model by up to one
    # spacing per side, so the reconstruction can be slightly smaller -
    # but never much smaller.
    spacings = []
    for fam in (plan.family_a, plan.family_b):
        offs = sorted(fam.offsets)
        if len(offs) > 1:
            spacings.append(max(b - a for a, b in zip(offs, offs[1:])))
    max_gap = 2.0 * max(spacings) if spacings else 2.0 * args.thickness
    orig_extent = hi - lo
    rec_extent = recon.bounds[1] - recon.bounds[0]
    for axis, (o, r) in enumerate(zip(orig_extent, rec_extent)):
        if r < o - max_gap:
            fail(f"axis {axis}: reconstructed extent {r:.1f} mm is more "
                 f"than {max_gap:.1f} mm smaller than the original "
                 f"{o:.1f} mm")

    n_sheets = len(list(out_dir.glob(f"*.{args.format}")))
    print(f"check_interlock_reconstruction ({args.format}"
          f"{', single-parts' if args.single_parts else ''}): "
          f"{n_sheets} sheet file(s), {len(expected_parts)} plates, "
          f"watertight, volume within 3% of the plan "
          f"({recon.volume:.0f} vs {expected_volume:.0f} mm^3)")
    if not keep:
        import shutil
        shutil.rmtree(out_dir, ignore_errors=True)


if __name__ == "__main__":
    main()
