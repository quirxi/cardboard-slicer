#!/usr/bin/env python3
"""Verify the realistic museum scan models end to end.

This check is the "reality anchor" of the test collection: real scans
published under CC0 (The Metropolitan Museum of Art and the
Smithsonian), with the typical museum-scan artifacts (100k+ faces,
holes, non-manifold edges). Unlike the unit workflow this needs
fast-simplification, so it runs locally only - the CI installs
requirements.txt without it.

Checks:

1. Watertight / manifold-enough models (Met elephant chessman,
   Smithsonian pteranodon limb, white-tailed deer skull): the full
   papercraft pipeline must succeed on the original scan -
   `--reduce-to N --unfold` produces sheet SVGs with cuts, folds, edge
   numbers and net tags, and `--reconstruct` folds the meta back into
   a watertight mesh whose volume/area match the reduced reference
   model.
2. Models with holes / non-manifold edges (Met voussoir, Met Ugolino,
   Smithsonian porcupinefish - photogrammetry AND CT scan artifacts):
   unfolding must fail with a clean, helpful SystemExit (exit code 1,
   "could not be polygonized" hint about mesh repair) and never with a
   Python traceback.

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

# (model, --reduce-to budget) - must run the full pipeline
PASS_MODELS = [
    (REPO / "tests/met-elephant/elephant-chessman.stl", "400"),
    (REPO / "tests/pteranodon/pteranodon-limb.stl", "400"),
    (REPO / "tests/deer-skull/deer-skull.stl", "400"),
]

# (model, --reduce-to budget) - must refuse cleanly (holes/non-manifold)
BROKEN_MODELS = [
    (REPO / "tests/met-voussoir/voussoir.stl", "400"),
    (REPO / "tests/met-ugolino/ugolino.stl", "300"),
    (REPO / "tests/diodon/diodon-hystrix.stl", "400"),
]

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


def check_pass(model: Path, faces: str) -> None:
    """Manifold-enough scan: reduce -> unfold -> reconstruct round trip."""
    import trimesh

    name = model.parent.name
    with tempfile.TemporaryDirectory(prefix="realistic-") as tmp:
        out = Path(tmp)

        # reference: the reduced mesh the nets were built from
        red = run_cli(model, ["--reduce-to", faces], out)
        if red.returncode != 0:
            fail(f"{name}: reduce CLI failed ({red.returncode}):\n"
                 f"{red.stdout}\n{red.stderr}")
            return
        ref_path = out / f"{model.stem}-{faces}f.stl"
        if not ref_path.exists():
            fail(f"{name}: reduce CLI wrote no {ref_path.name}")
            return
        ref = trimesh.load(ref_path)
        print(f"{name}: reduce -> {ref_path.name}, {len(ref.faces)} faces")

        # unfold the reduced mesh
        unfold_dir = out / "unfold"
        unfold_dir.mkdir()
        proc = run_cli(model, ["--reduce-to", faces, "--unfold"],
                       unfold_dir)
        if proc.returncode != 0:
            fail(f"{name}: unfold CLI failed ({proc.returncode}):\n"
                 f"{proc.stdout}\n{proc.stderr}")
            return
        svgs = sorted(unfold_dir.glob("unfold-*.svg"))
        if not svgs:
            fail(f"{name}: unfold CLI produced no unfold-*.svg sheets")
            return
        for svg in svgs:
            text = svg.read_text(encoding="utf-8")
            for group_id in ("cuts", "fold-mountain", "fold-valley",
                             "numbers"):
                if f'<g id="{group_id}">' not in text:
                    fail(f"{name}/{svg.name}: no {group_id} group found")
        # net tags are emitted only when some facet offers room; on
        # small-facet scans (thin bones) every tag is skipped gracefully
        has_tags = any('<g id="net-tags">' in s.read_text(encoding="utf-8")
                       for s in svgs)
        print(f"{name}: unfold -> {len(svgs)} sheet(s) with "
              f"cuts/folds/numbers" + (", tags" if has_tags else ""))

        # reconstruct round trip against the reduced reference
        rec = subprocess.run(
            [sys.executable, str(REPO / "slicer.py"),
             "--reconstruct", str(unfold_dir)],
            capture_output=True, text=True)
        if rec.returncode != 0:
            fail(f"{name}: reconstruct CLI failed ({rec.returncode}):\n"
                 f"{rec.stdout}\n{rec.stderr}")
            return
        rec_path = unfold_dir / "reconstructed.stl"
        if not rec_path.exists():
            fail(f"{name}: reconstruct CLI wrote no reconstructed.stl")
            return
        rec_mesh = trimesh.load(rec_path)
        vol_rel = abs(rec_mesh.volume - ref.volume) / max(abs(ref.volume),
                                                         1e-9)
        area_rel = abs(rec_mesh.area - ref.area) / max(ref.area, 1e-9)
        if vol_rel > 1e-3:
            fail(f"{name}: reconstructed volume {rec_mesh.volume:.1f} "
                 f"differs from the reduced reference {ref.volume:.1f} "
                 f"({vol_rel:.4%})")
        if area_rel > 1e-3:
            fail(f"{name}: reconstructed area {rec_mesh.area:.1f} "
                 f"differs from the reduced reference {ref.area:.1f} "
                 f"({area_rel:.4%})")
        if not rec_mesh.is_watertight:
            if ref.is_watertight:
                fail(f"{name}: reconstructed mesh is not watertight")
            else:
                # the reduced reference carries non-manifold edges the
                # fold-back cannot heal either - report, do not fail
                print(f"{name}: reconstruct -> non-watertight like the "
                      f"reduced reference")
        print(f"{name}: reconstruct -> volume within {vol_rel:.4%}, "
              f"area within {area_rel:.4%}")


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
    missing = [p for p, _ in PASS_MODELS + BROKEN_MODELS if not p.exists()]
    if missing:
        print("FAIL: missing models: "
              + ", ".join(str(p) for p in missing))
        return 1
    for model, faces in PASS_MODELS:
        check_pass(model, faces)
    for model, faces in BROKEN_MODELS:
        check_broken(model, faces)
    if failed:
        print("REALISTIC CHECKS FAILED")
        return 1
    print("ALL REALISTIC CHECKS PASSED")
    return 0


if __name__ == "__main__":
    sys.exit(main())
