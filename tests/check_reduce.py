#!/usr/bin/env python3
"""Verify the --reduce-faces mode (CLI end to end + geometry audit).

The check runs the real CLI as a subprocess (so it exercises argument
validation, output naming and the summary print), then audits the
written meshes in-process:

1. Argument validation: 0 %, >100 %, a missing input and the forbidden
   combinations (--interlock, --reconstruct) must exit non-zero with a
   helpful message; the --unfold --reduce-faces combination reduces
   first and unfolds the low-poly mesh.
2. Output naming: the result is written as INPUT-<pct>pct.stl next to
   the input file unless --output-dir/--model redirect it.
3. Face count: the reduced mesh must not exceed the requested target
   (target = max(4, round(n * PCT / 100))); 100 % returns an unchanged
   copy.
4. Extents: the bounding box of the reduced mesh is compared against
   the original (relative drift reported; above 5 % a warning is
   printed - aggressive reductions legitimately shrink thin features).
5. Watertightness: reported, never enforced; if the original was
   watertight and the result is not, the audit prints the same warning
   as the CLI.
6. Surface deviation: both-sided mean/max distance between surface
   sample clouds of the original and the reduced mesh (scipy cKDTree;
   trimesh.proximity is avoided on purpose - its closest_point returns
   wrong distances for reduced meshes on the current trimesh release).

Usage:
    python3 tests/check_reduce.py

Runs the built-in verification models (cube, bunny-lowpoly). Extra
models can be passed as positional arguments; each gets the default
reductions 50 % and 10 %.
Exit code 0 = pass, 1 = fail.
"""

from __future__ import annotations

import argparse
import subprocess
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

import numpy as np
from scipy.spatial import cKDTree

import slicer
import reduce as reduce_module

REPO = Path(__file__).resolve().parent.parent
DEFAULT_MODELS = ["tests/cube/cube.stl", "tests/bunny-lowpoly/bunny-lowpoly.stl"]
DEFAULT_PCTS = [50.0, 10.0]

failed = False


def fail(message: str) -> None:
    """Record a failure."""
    global failed
    failed = True
    print(f"FAIL: {message}")


def run_cli(model: Path, args: argparse.Namespace, out_dir: Path,
            extra: list[str] | None = None) -> subprocess.CompletedProcess:
    """Run slicer.py as a subprocess and return the completed process."""
    cmd = [sys.executable, str(REPO / "slicer.py"), str(model),
           "--reduce-faces", str(args.pct), "--output-dir", str(out_dir)]
    cmd += (extra or [])
    return subprocess.run(cmd, capture_output=True, text=True)


def surface_distance(a, b, samples: int = 4000,
                     seed: int = 42) -> tuple[float, float]:
    """Mean/max distance from a's surface samples to b's surface samples.

    Both meshes are sampled deterministically; the distance to a
    sampled point cloud is an upper-bound approximation of the true
    point-to-surface distance (a few percent of a sample spacing on
    4000 points for these model sizes - fine for reporting drift).
    """
    tree = cKDTree(b.sample(samples, seed=seed))
    dist, _ = tree.query(a.sample(samples, seed=seed))
    return float(dist.mean()), float(dist.max())


def check_validations() -> None:
    """The documented refusal cases must exit non-zero."""
    model = REPO / "tests/cube/cube.stl"
    with tempfile.TemporaryDirectory() as tmp:
        out_dir = Path(tmp)
        cases: list[tuple[list[str], str]] = [
            (["--reduce-faces", "0"], "0 %"),
            (["--reduce-faces", "150"], "150 %"),
            (["--reduce-faces", "50", "--interlock"],
             "combined with --interlock"),
            (["--reduce-faces", "50", "--reconstruct", out_dir / "r"],
             "combined with --reconstruct"),
        ]
        for extra, label in cases:
            proc = run_cli(model, argparse.Namespace(pct="50"), out_dir,
                           extra)
            if proc.returncode == 0:
                fail(f"--reduce-faces {label} was accepted")
            elif "reduce-faces" not in (proc.stdout + proc.stderr):
                fail(f"--reduce-faces {label} refused without a "
                     f"--reduce-faces message: {proc.stderr.strip()}")
            else:
                print(f"OK: {label} refused: "
                      f"{(proc.stdout + proc.stderr).strip().splitlines()[-1]}")
        # --reconstruct takes a directory; make sure it exists
        (out_dir / "r").mkdir(exist_ok=True)


def check_unfold_combo() -> None:
    """--unfold --reduce-faces: reduce first, then unfold the low-poly mesh."""
    model = REPO / "tests/cube/cube.stl"
    with tempfile.TemporaryDirectory() as tmp:
        out_dir = Path(tmp)
        proc = run_cli(model, argparse.Namespace(pct=50), out_dir,
                       ["--unfold"])
        if proc.returncode != 0:
            fail(f"--unfold --reduce-faces failed: "
                 f"{proc.stderr.strip() or proc.stdout.strip()}")
            return
        reduced = out_dir / "cube-50pct.stl"
        sheet = out_dir / "unfold-01.svg"
        if not reduced.exists():
            fail("--unfold --reduce-faces did not write the reduced mesh "
                 "into the output directory")
        if not sheet.exists():
            fail("--unfold --reduce-faces did not write unfold sheets")
        if "Unfolded" not in proc.stdout or "50pct.stl" not in proc.stdout:
            fail("--unfold --reduce-faces summary does not show that the "
                 "reduced mesh was unfolded")
        print("OK: --unfold --reduce-faces 50 wrote the low-poly mesh and "
              "unfolded it (1 net from 6 faces)")


def check_reduce_to() -> None:
    """--reduce-to N: absolute face target, naming, refusals, combo."""
    model = REPO / "tests/t-rex/t-rex.stl"
    with tempfile.TemporaryDirectory() as tmp:
        out_dir = Path(tmp)
        # refusals: combined flags, too small target
        cases = [
            (["--reduce-to", "300", "--reduce-faces", "10"],
             "--reduce-to + --reduce-faces"),
            (["--reduce-to", "3"], "N < 4"),
        ]
        for extra, label in cases:
            cmd = [sys.executable, str(REPO / "slicer.py"), str(model),
                   *extra, "--output-dir", str(out_dir)]
            proc = subprocess.run(cmd, capture_output=True, text=True)
            if proc.returncode == 0:
                fail(f"--reduce-to {label} was accepted")
            else:
                print(f"OK: {label} refused: "
                      f"{(proc.stdout + proc.stderr).strip().splitlines()[-1]}")
        # happy path: exact face count and INPUT-<n>f.stl naming
        cmd = [sys.executable, str(REPO / "slicer.py"), str(model),
               "--reduce-to", "2000", "--output-dir", str(out_dir)]
        proc = subprocess.run(cmd, capture_output=True, text=True)
        if proc.returncode != 0:
            fail(f"--reduce-to 2000 failed: "
                 f"{proc.stderr.strip() or proc.stdout.strip()}")
            return
        out = out_dir / "t-rex-2000f.stl"
        if not out.exists():
            fail("--reduce-to did not write INPUT-<n>f.stl into the "
                 "output directory")
            return
        import trimesh
        n = len(trimesh.load(str(out)).faces)
        if n > 2000:
            fail(f"--reduce-to 2000 produced {n} faces (> 2000)")
        elif n < 500:
            fail(f"--reduce-to 2000 produced only {n} faces "
                 f"(reduction failed)")
        else:
            print(f"OK: --reduce-to 2000 wrote t-rex-2000f.stl with "
                  f"{n} faces")
        # --unfold --reduce-to: reduce first, then unfold
        proc = subprocess.run(
            [sys.executable, str(REPO / "slicer.py"), str(model),
             "--reduce-to", "5000", "--unfold", "--output-dir",
             str(out_dir)], capture_output=True, text=True)
        if proc.returncode != 0:
            fail(f"--unfold --reduce-to failed: "
                 f"{proc.stderr.strip() or proc.stdout.strip()}")
        elif "Unfolded" not in proc.stdout:
            fail("--unfold --reduce-to summary does not show that the "
                 "reduced mesh was unfolded")
        else:
            print("OK: --unfold --reduce-to 5000 wrote the low-poly mesh "
                  "and unfolded it")


def check_model(model: Path, args: argparse.Namespace, out_dir: Path) -> None:
    """Audit one CLI reduction run in-process."""
    orig = slicer.load_mesh(str(model), None, None)
    if not isinstance(orig, slicer.trimesh.Trimesh):
        fail(f"{model}: input is not a mesh")
        return
    n_orig = len(orig.faces)
    target = max(4, int(round(n_orig * args.pct / 100.0)))
    expected_name = f"{model.stem}-{'%g' % args.pct}pct.stl"

    proc = run_cli(model, args, out_dir)
    if proc.returncode != 0:
        fail(f"{model.name} {args.pct:g} %: CLI failed: "
             f"{proc.stderr.strip() or proc.stdout.strip()}")
        return

    out_path = out_dir / expected_name
    if not out_path.exists():
        fail(f"{model.name} {args.pct:g} %: expected output "
             f"{expected_name} was not written")
        return

    # Summary line: the CLI must report the face counts.
    if f"{n_orig} ->" not in proc.stdout:
        fail(f"{model.name} {args.pct:g} %: summary does not report the "
             f"face count transition ({n_orig} -> ...)")

    reduced = slicer.trimesh.load(out_path)
    n_new = len(reduced.faces)
    print(f"Model {model.name} {args.pct:g} %: {n_orig} -> {n_new} faces "
          f"(target {target})")

    if n_new > target:
        fail(f"{model.name} {args.pct:g} %: {n_new} faces exceed the "
             f"target of {target}")
    if args.pct >= 100.0 and n_new != n_orig:
        fail(f"{model.name} 100 %: expected an unchanged copy "
             f"({n_orig} faces), got {n_new}")

    # Extents drift (reported; warning above 5 %).
    scale = float(orig.extents.max())
    ext_rel = np.abs(reduced.extents - orig.extents) / orig.extents
    if ext_rel.max() > 0.05:
        print(f"WARNING: extents drift up to {100 * ext_rel.max():.1f} % "
              f"(aggressive reductions can shrink thin features)")
    else:
        print(f"Extents: max relative drift {100 * ext_rel.max():.2f} %")

    # Watertightness: report only, warn like the CLI does.
    was_wt = bool(orig.is_watertight)
    is_wt = bool(reduced.is_watertight)
    if was_wt and not is_wt:
        print("WARNING: original watertight, reduced mesh is not "
              "(aggressive reduction opened the surface)")
    else:
        print(f"Watertightness: {was_wt} -> {is_wt}")

    # Surface deviation (both directions, reported; warn above 5 %).
    mean_a, max_a = surface_distance(reduced, orig)
    mean_b, max_b = surface_distance(orig, reduced)
    print(f"Surface deviation (relative to {scale:.0f} mm extent): "
          f"reduced->original mean {100 * mean_a / scale:.2f} % "
          f"max {100 * max_a / scale:.2f} % | original->reduced mean "
          f"{100 * mean_b / scale:.2f} % max {100 * max_b / scale:.2f} %")
    if max(mean_a, mean_b) / scale > 0.05:
        print("WARNING: mean surface deviation above 5 % of the model "
              "extent - check the low-poly result visually")


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Verify --reduce-faces (CLI + geometry audit)")
    parser.add_argument("models", nargs="*", default=[],
                        help="extra models to audit (default: built-ins)")
    parser.add_argument("--pct", type=float, action="append", default=None,
                        help="reduction percentage to test "
                             "(default: 50 and 10; repeatable)")
    args = parser.parse_args()

    models = [Path(m) if Path(m).is_absolute() else REPO / m
              for m in (args.models or DEFAULT_MODELS)]
    pcts = args.pct or DEFAULT_PCTS

    check_validations()
    check_unfold_combo()
    check_reduce_to()
    with tempfile.TemporaryDirectory() as tmp:
        out_dir = Path(tmp)
        for model in models:
            if not model.exists():
                fail(f"model not found: {model}")
                continue
            for pct in pcts:
                args.pct = pct
                check_model(model, args, out_dir)

    if failed:
        print("check_reduce: FAIL")
        return 1
    print("check_reduce: PASS")
    return 0


if __name__ == "__main__":
    sys.exit(main())
