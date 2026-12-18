#!/usr/bin/env python3
"""Verify the realistic Met CC0 scan models end to end.

This check is the "reality anchor" of the test collection: three real
photogrammetry scans published by The Metropolitan Museum of Art under
CC0, with the typical scan artifacts (100k faces, holes, non-manifold
edges). Unlike the unit workflow this needs fast-simplification, so it
runs locally only - the CI installs requirements.txt without it.

Checks:

1. Elephant chessman (watertight, single body): the full papercraft
   pipeline must succeed on the original scan -
   `--reduce-to 400 --unfold` produces sheet SVGs with cuts, folds,
   edge numbers and net tags, and `--reconstruct` folds the meta back
   into a watertight mesh whose volume/area match the reduced
   reference model.
2. Voussoir and Ugolino (not watertight): unfolding must fail with a
   clean, helpful SystemExit (exit code 1, "could not be polygonized"
   hint about mesh repair) and never with a Python traceback.

Usage:
    python3 tests/check_realistic.py

Exit code 0 = pass, 1 = fail.
"""

from __future__ import annotations

import subprocess
import sys
import tempfile
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent

ELEPHANT = REPO / "tests/met-elephant/elephant-chessman.stl"
VOUSSOIR = REPO / "tests/met-voussoir/voussoir.stl"
UGOLINO = REPO / "tests/met-ugolino/ugolino.stl"

failed = False


def fail(message: str) -> None:
    """Record a failure."""
    global failed
    failed = True
    print(f"FAIL: {message}")


def run_cli(model: Path, extra: list[str],
            out_dir: Path) -> subprocess.CompletedProcess:
    """Run slicer.py as a subprocess with an --output-dir."""
    cmd = [sys.executable, str(REPO / "slicer.py"), str(model),
           "--output-dir", str(out_dir)] + extra
    return subprocess.run(cmd, capture_output=True, text=True)


def check_elephant() -> None:
    """Watertight scan: reduce -> unfold -> reconstruct round trip."""
    import trimesh

    with tempfile.TemporaryDirectory(prefix="realistic-") as tmp:
        out = Path(tmp)

        # reference: the reduced mesh the nets were built from
        red = run_cli(ELEPHANT, ["--reduce-to", "400"], out)
        if red.returncode != 0:
            fail(f"reduce CLI failed ({red.returncode}):\n"
                 f"{red.stdout}\n{red.stderr}")
            return
        ref_path = out / "elephant-chessman-400f.stl"
        if not ref_path.exists():
            fail(f"reduce CLI wrote no {ref_path.name}")
            return
        ref = trimesh.load(ref_path)
        print(f"reduce: {ref_path.name}, {len(ref.faces)} faces")

        # unfold the reduced mesh
        unfold_dir = out / "unfold"
        unfold_dir.mkdir()
        proc = run_cli(ELEPHANT, ["--reduce-to", "400", "--unfold"],
                       unfold_dir)
        if proc.returncode != 0:
            fail(f"unfold CLI failed ({proc.returncode}):\n"
                 f"{proc.stdout}\n{proc.stderr}")
            return
        svgs = sorted(p for p in unfold_dir.glob("unfold-*.svg")
                      if p.name != "unfold-guide.svg")
        if not svgs:
            fail("unfold CLI produced no unfold-*.svg sheets")
            return
        # the assembly guide is a printable overview, not a laser sheet:
        # only require its existence here, the sheet checks run on the
        # real sheets
        if not (unfold_dir / "unfold-guide.svg").is_file():
            fail("unfold CLI did not write unfold-guide.svg")
            return
        for svg in svgs:
            text = svg.read_text(encoding="utf-8")
            for group_id in ("UNFOLD_CUT", "UNFOLD_FOLD_MTN",
                             "UNFOLD_FOLD_VAL", "UNFOLD_TEXT"):
                if f'<g id="{group_id}"' not in text:
                    fail(f"{svg.name}: no {group_id} layer found")
        print(f"unfold: {len(svgs)} sheet(s) with cuts/folds/numbers/tags")

        # reconstruct round trip against the reduced reference
        rec = subprocess.run(
            [sys.executable, str(REPO / "slicer.py"),
             "--reconstruct", str(unfold_dir)],
            capture_output=True, text=True)
        if rec.returncode != 0:
            fail(f"reconstruct CLI failed ({rec.returncode}):\n"
                 f"{rec.stdout}\n{rec.stderr}")
            return
        rec_path = unfold_dir / "reconstructed.stl"
        if not rec_path.exists():
            fail("reconstruct CLI wrote no reconstructed.stl")
            return
        rec_mesh = trimesh.load(rec_path)
        vol_rel = abs(rec_mesh.volume - ref.volume) / max(abs(ref.volume),
                                                         1e-9)
        area_rel = abs(rec_mesh.area - ref.area) / max(ref.area, 1e-9)
        if vol_rel > 1e-3:
            fail(f"reconstructed volume {rec_mesh.volume:.1f} differs "
                 f"from the reduced reference {ref.volume:.1f} "
                 f"({vol_rel:.4%})")
        if area_rel > 1e-3:
            fail(f"reconstructed area {rec_mesh.area:.1f} differs from "
                 f"the reduced reference {ref.area:.1f} "
                 f"({area_rel:.4%})")
        if not rec_mesh.is_watertight:
            fail("reconstructed mesh is not watertight")
        print(f"reconstruct: watertight, volume within "
              f"{vol_rel:.4%}, area within {area_rel:.4%}")


def check_broken(model: Path, faces: str) -> None:
    """Non-watertight scan: clean refusal, never a traceback."""
    name = model.parent.name
    with tempfile.TemporaryDirectory(prefix="realistic-") as tmp:
        proc = run_cli(model, ["--reduce-to", faces, "--unfold"],
                       Path(tmp))
    if proc.returncode == 0:
        fail(f"{name}: unfold succeeded on a mesh that cannot be "
             f"polygonized (expected exit 1)")
        return
    if "Traceback" in proc.stderr:
        fail(f"{name}: unfold crashed with a traceback instead of a "
             f"clean message:\n{proc.stderr}")
        return
    if "could not be polygonized" not in proc.stderr + proc.stdout:
        fail(f"{name}: exit {proc.returncode} but the expected "
             f"'could not be polygonized' hint is missing:\n"
             f"{proc.stdout}\n{proc.stderr}")
        return
    print(f"{name}: clean refusal (exit {proc.returncode}, repair hint "
          f"shown)")


def main() -> int:
    """Run all realistic-model checks."""
    missing = [p for p in (ELEPHANT, VOUSSOIR, UGOLINO) if not p.exists()]
    if missing:
        print("FAIL: missing models: "
              + ", ".join(str(p) for p in missing))
        return 1
    check_elephant()
    check_broken(VOUSSOIR, "400")
    check_broken(UGOLINO, "300")
    if failed:
        print("REALISTIC CHECKS FAILED")
        return 1
    print("ALL REALISTIC CHECKS PASSED")
    return 0


if __name__ == "__main__":
    sys.exit(main())
