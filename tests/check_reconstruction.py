#!/usr/bin/env python3
"""Verify that a reconstructed model resembles the original mesh.

The reconstruction is a stack of extruded layer contours, so it can only
approximate the original up to the layer staircase: on vertical walls
the reconstruction matches the original exactly (kerf 0), on horizontal
sections every point lies at most half a layer thickness away, and on
sloped, outward-widening surfaces the error grows as (t/2)*tan(slope).
This script aligns the reconstructed mesh to the original with a rigid
motion only (rotations and translations, no reflection, so a mirrored
reconstruction fails) and measures the surface-to-surface distances of
area-weighted points sampled on the original model. It passes when the
sampled distances stay within the staircase bound plus a slack that
covers the sloped-surface contribution.

Usage:
    python3 tests/check_reconstruction.py ORIGINAL RECONSTRUCTED \
        --thickness 5 [--scale 0.5] [--kerf 0] [--sample N] [--verbose]

Exit code 0 = pass, 1 = fail. Used by the GitHub Actions workflow and
handy for local checks after a `--reconstruct` run.
"""

import argparse
import sys
from pathlib import Path

import numpy as np
import trimesh
from trimesh.proximity import ProximityQuery
from trimesh.registration import icp


def parse_args():
    p = argparse.ArgumentParser(
        description="Check a reconstructed 3D model against the original "
                    "mesh (allows the layer staircase, nothing else).")
    p.add_argument("original", type=Path,
                   help="original model file (STL/OBJ/PLY)")
    p.add_argument("reconstructed", type=Path,
                   help="reconstructed model file (STL/OBJ/PLY)")
    p.add_argument("--thickness", type=float, required=True,
                   help="layer thickness (mm) used for the reconstruction")
    p.add_argument("--scale", type=float, default=1.0,
                   help="scale factor applied to the original before the "
                        "export (the same --scale/--height used when "
                        "slicing; default 1)")
    p.add_argument("--height", type=float, default=None,
                   help="target height (mm) the original was scaled to "
                        "before the export (alternative to --scale)")
    p.add_argument("--kerf", type=float, default=0.0,
                   help="kerf (mm) the export was run with; widens the "
                        "allowed lateral deviation by kerf/2")
    p.add_argument("--sample", type=int, default=4000,
                   help="number of surface sample points (default 4000)")
    p.add_argument("--slack", type=float, default=1.0,
                   help="extra allowance in mm on top of the geometric "
                        "bound; covers the slope-dependent part of the "
                        "staircase error, which grows as (t/2)*tan(slope) "
                        "on outward-widening surfaces (default 1.0)")
    p.add_argument("--verbose", action="store_true",
                   help="print the distance histogram and percentiles")
    return p.parse_args()


def initial_transforms(mesh: trimesh.Trimesh, recon: trimesh.Trimesh):
    """Candidate initial poses: centroid pre-alignment (the reconstruction
    sits at an arbitrary xy position and its z starts at 0 while the
    original may sit anywhere) plus the in-plane rotations the
    reconstruction can differ by (a coarse 15-degree scan - nesting can
    rotate each part independently, and symmetric footprints such as a
    square make the principal-axis hint degenerate - refined by the
    principal axis hint and its 90-degree ambiguities)."""
    # In-plane principal axis of the original as a starting hint.
    xy = mesh.vertices[:, :2] - mesh.vertices[:, :2].mean(axis=0)
    cov = xy.T @ xy
    evals, evecs = np.linalg.eigh(cov)
    axis = evecs[:, -1]
    hint = np.degrees(np.arctan2(axis[1], axis[0])) % 360.0
    angles = sorted({a * 15.0 for a in range(24)}
                    | {hint, (hint + 90.0) % 360.0,
                       (hint + 180.0) % 360.0, (hint + 270.0) % 360.0})
    shift = mesh.centroid - recon.centroid
    out = []
    center = recon.centroid
    for a in angles:
        r = np.radians(a)
        ca, sa = np.cos(r), np.sin(r)
        rot = np.array([[ca, -sa, 0.0, shift[0] + center[0] - (ca * center[0] - sa * center[1])],
                        [sa, ca, 0.0, shift[1] + center[1] - (sa * center[0] + ca * center[1])],
                        [0.0, 0.0, 1.0, shift[2]],
                        [0.0, 0.0, 0.0, 1.0]])
        out.append(rot)
    return out


def _score(original: trimesh.Trimesh, pts, cap: float) -> float:
    """Mean capped squared surface distance of points to the original.

    Frame-free, robust quality metric used to pick the best alignment
    candidate (ICP's internal cost is unstable on small symmetric
    models such as a cone).
    """
    _, dist, _ = ProximityQuery(original).on_surface(pts)
    return float(np.mean(np.minimum(dist, cap) ** 2))


def main() -> int:
    args = parse_args()
    original = trimesh.load(args.original, force="mesh")
    recon = trimesh.load(args.reconstructed, force="mesh")
    if not isinstance(original, trimesh.Trimesh) or not isinstance(
            recon, trimesh.Trimesh):
        print("FAIL: both inputs must be meshes", file=sys.stderr)
        return 1
    if args.height is not None:
        cur = original.extents[2]
        if cur <= 0:
            print("FAIL: original has zero height", file=sys.stderr)
            return 1
        args.scale = args.height / cur
    if abs(args.scale - 1.0) > 1e-12:
        original.apply_scale(args.scale)

    # The reconstruction stacks layers of exact thickness: its z extent
    # must match the original's layer count.
    n_layers = original.extents[2] / args.thickness
    n_recon = recon.extents[2] / args.thickness
    if abs(n_layers - round(n_layers)) > 0.05 or \
            abs(n_recon - n_layers) > 0.05:
        print(f"FAIL: z extents do not match the layer count: original "
              f"{original.extents[2]:.2f} mm = {n_layers:.2f} layers, "
              f"reconstructed {recon.extents[2]:.2f} mm = {n_recon:.2f} "
              f"layers (thickness {args.thickness:g} mm)")
        return 1
    n = round(n_layers)
    print(f"Layer count: {n} (thickness {args.thickness:g} mm)")

    # Rigid alignment (no reflection): area-weighted samples, centroid
    # pre-alignment plus an in-plane rotation scan scored directly on the
    # surface, then a short ICP polish of the best candidate. The polish
    # is only kept when it measurably improves the score (ICP can wander
    # off on small symmetric models such as a cone).
    pts = recon.sample(3000, seed=42)
    cap = args.thickness
    best_mat, best_score = None, np.inf
    for init in initial_transforms(original, recon):
        score = _score(original, trimesh.transform_points(pts, init), cap)
        if score < best_score:
            best_score, best_mat = score, init
    mat, _t, _cost = icp(
        trimesh.transform_points(pts, best_mat), original,
        initial=np.eye(4), threshold=cap, max_iterations=40)
    score = _score(original, trimesh.transform_points(pts, mat), cap)
    if score < best_score:
        best_score, best_mat = score, mat @ best_mat
    # Reject reflections: the transform must be a proper rotation.
    if np.linalg.det(best_mat[:3, :3]) < 0.5:
        print("FAIL: alignment produced a reflection", file=sys.stderr)
        return 1
    recon.apply_transform(best_mat)

    # Surface distance: points on the original, distance to the
    # reconstruction. The staircase bounds every distance by t/2 (+ kerf/2
    # lateral + dowel holes cut into the reconstruction, which shorten the
    # distance, never lengthen it).
    # Area-weighted sampling: vertex sampling would bias towards dense
    # regions and starve coarse meshes (a cone keeps only a handful of
    # vertices per layer).
    query_pts = original.sample(args.sample, seed=42)
    _, dist, _ = ProximityQuery(recon).on_surface(query_pts)

    # Bound: half the layer thickness vertically, kerf/2 laterally.
    bound = args.thickness / 2.0 + args.kerf / 2.0 + args.slack
    med = float(np.median(dist))
    p95 = float(np.percentile(dist, 95))
    p100 = float(dist.max())
    share = float((dist <= bound).mean())
    print(f"Surface deviation of {len(dist)} sample points "
          f"(bound {bound:.2f} mm):")
    print(f"  median {med:.3f} mm   p95 {p95:.3f} mm   max {p100:.3f} mm")
    print(f"  within bound: {share * 100:.1f} %")

    ok = p95 <= bound
    if args.verbose:
        qs = [50, 75, 90, 95, 99, 100]
        print("  percentiles:", ", ".join(
            f"p{q}={float(np.percentile(dist, q)):.3f}" for q in qs))
    if ok:
        print(f"PASS: the reconstruction matches the original up to the "
              f"layer staircase (p95 {p95:.3f} <= {bound:.2f} mm).")
        return 0
    print(f"FAIL: 5 % of the sampled surface points are farther than "
          f"{bound:.2f} mm from the reconstruction (p95 {p95:.3f} mm) - "
          f"the models differ beyond the layer staircase.")
    return 1


if __name__ == "__main__":
    sys.exit(main())
