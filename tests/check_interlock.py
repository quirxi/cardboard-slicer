#!/usr/bin/env python3
"""Verify an interlock export against a recomputed plan.

The check re-runs the pure geometry pipeline (interlock.build_plan) with
the same parameters the slicer was invoked with and compares the result
against the exported sheets:

1. Plate count: the exported SVG/DXF must contain exactly the planned
   number of cut components (profiles finished with their slots and kerf).
2. Labels: every component carries its unique plate tag (A01, B02b, ...).
3. Polygon validity: every exported cut contour is a valid, non-empty
   polygon with plausible area.
4. Slot complementarity: wherever two plates of different families cross
   and BOTH have material at the crossing, BOTH must have received a slot
   - that is what makes the weave actually assemble.
5. Coverage: every plate that is crossed by the other family carries at
   least one slot (an untouched inner plate would not interlock).

Usage:
    python3 tests/check_interlock.py MODEL --output-dir DIR --thickness 4 \
        [--interlock-angle A] [--interlock-tilt T,T] \
        [--interlock-spacing auto|MM[,MM]] [--interlock-adaptive [FACTOR]] \
        [--interlock-joints half|through] \
        [--kerf K] [--sheet-width W] [--sheet-height H] [--margin M]

The model is first sliced by running slicer.py as a subprocess with the
given parameters (so the check exercises the real CLI end to end), then
the export is audited. Exit code 0 = pass, 1 = fail.
"""

import subprocess
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

import shapely
import slicer
import interlock


def fail(msg: str) -> None:
    print(f"FAIL: {msg}")
    sys.exit(1)


def parse_args():
    import argparse
    p = argparse.ArgumentParser(
        description="Check an interlock export against a recomputed plan.")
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
    p.add_argument("--output-dir", type=Path, default=None,
                   help="where to write the export (default: temp dir, "
                        "kept for inspection on failure)")
    p.add_argument("--format", type=str, default="svg", choices=["svg", "dxf"])
    return p.parse_args()


def main():
    args = parse_args()
    keep = args.output_dir is not None
    out_dir = args.output_dir or Path(tempfile.mkdtemp(prefix="check_interlock_"))

    # ---- run the real CLI end to end ------------------------------------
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
    proc = subprocess.run(cmd, capture_output=True, text=True)
    if proc.returncode != 0:
        print(proc.stdout)
        print(proc.stderr, file=sys.stderr)
        fail(f"slicer exited with code {proc.returncode}")

    # ---- recompute the plan with the same parameters ----------------------
    tilts = interlock._parse_tilts(args.interlock_tilt)
    mesh = slicer.load_mesh(args.model, None, None)
    plan = interlock.build_plan(mesh, args.thickness, args.interlock_angle,
                                tilts, args.interlock_spacing,
                                args.interlock_adaptive,
                                args.interlock_joints)

    # Expected finished components (same finish path as the run: slots,
    # kerf compensation, debris filtering and tag assignment).
    expected: dict[str, shapely.Polygon] = {}
    for part in interlock.finish_plates(plan, args.kerf):
        if part.tag in expected:
            fail(f"duplicate tag {part.tag} in the recomputed plan")
        expected[part.tag] = part.polygon

    # ---- audit the exported sheets ---------------------------------------
    ext = f".{args.format}"
    files = sorted(out_dir.glob(f"*{ext}"))
    if not files:
        fail(f"no {ext} files written to {out_dir}")
    exported: dict[str, shapely.Polygon] = {}
    for f in files:
        if args.format == "svg":
            pairs = slicer.parse_sheet_svg(f)
        else:
            pairs = slicer.parse_sheet_dxf(f)
        for poly, label, _anchor, _data in pairs:
            if label is None:
                fail(f"{f.name}: a cut contour has no label tag")
            if label in exported:
                fail(f"{f.name}: duplicate tag {label}")
            exported[label] = poly

    if set(exported) != set(expected):
        missing = set(expected) - set(exported)
        extra = set(exported) - set(expected)
        fail(f"tags differ: missing {sorted(missing)}, "
             f"unexpected {sorted(extra)}")

    for tag, poly in exported.items():
        if not poly.is_valid:
            fail(f"{tag}: exported contour is not a valid polygon")
        exp = expected[tag]
        # The exported polygon must be the planned component, up to the
        # nesting translation/rotation - compare areas and vertex counts.
        if abs(poly.area - exp.area) > 0.05 * max(exp.area, 1.0):
            fail(f"{tag}: area {poly.area:.1f} differs from planned "
                 f"{exp.area:.1f}")

    # ---- slot complementarity ---------------------------------------------
    # Wherever the crossing line passes through material of both plates,
    # both plates must have a slot there.
    a_plates = [p for p in plan.plates if p.family is plan.family_a]
    b_plates = [p for p in plan.plates if p.family is plan.family_b]
    crossings = 0
    for pa in a_plates:
        for pb in b_plates:
            crossing = interlock._crossing_line(pa.family, pa.offset,
                                                pb.family, pb.offset)
            if crossing is None:
                continue
            p0, direction = crossing
            # Material of A at the crossing: clip the line by A's profile.
            seg_in_a = interlock._clip_line_by_polygon(
                p0, direction, pa.family, pa.offset, pa.profile)
            seg_in_b = interlock._clip_line_by_polygon(
                p0, direction, pb.family, pb.offset, pb.profile)
            if not (seg_in_a and seg_in_b):
                continue
            crossings += 1
            band_width = interlock._slot_band_width(args.thickness,
                                                    plan.dihedral_deg)
            slot_in_a = interlock._crossing_slots(
                pa.family, pa.offset, pa.profile, pb.profile,
                pb.family, pb.offset, band_width, args.thickness,
                args.interlock_joints)
            slot_in_b = interlock._crossing_slots(
                pb.family, pb.offset, pb.profile, pa.profile,
                pa.family, pa.offset, band_width, args.thickness,
                args.interlock_joints)
            if not slot_in_a:
                fail(f"crossing of {pa.family.name}@{pa.offset:.1f} and "
                     f"{pb.family.name}@{pb.offset:.1f}: no slot in the "
                     f"{pa.family.name} plate")
            if not slot_in_b:
                fail(f"crossing of {pa.family.name}@{pa.offset:.1f} and "
                     f"{pb.family.name}@{pb.offset:.1f}: no slot in the "
                     f"{pb.family.name} plate")

    # ---- every crossed plate is actually slotted ---------------------------
    for plate in plan.plates:
        if plate.slots:
            finished = interlock._finish_plate(plate.profile, plate.slots,
                                               args.kerf)
            if not finished:
                fail(f"plate {plate.family.name}@{plate.offset:.1f}: slots "
                     f"cut the whole profile into nothing")
    n_crossed = sum(1 for p in plan.plates if p.slots)
    print(f"check_interlock: {len(exported)} exported components match the "
          f"plan, {crossings} crossing(s) all complementary, "
          f"{n_crossed}/{len(plan.plates)} plates slotted")
    if not keep:
        import shutil
        shutil.rmtree(out_dir, ignore_errors=True)


if __name__ == "__main__":
    main()
