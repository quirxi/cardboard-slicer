#!/usr/bin/env python3
"""Generate the test models used by tests/ and the reconstruct workflow.

Every model is written into its own directory as <name>/<name>.stl so the
naming stays uniform.  The cone is additionally exported as OBJ and PLY so
the input-format support can be tested as well.

Usage: python3 tests/make_test_models.py
"""

from pathlib import Path

import numpy as np
import trimesh

TESTS = Path(__file__).resolve().parent


def export(mesh: trimesh.Trimesh, name: str, formats=("stl",)) -> None:
    directory = TESTS / name
    directory.mkdir(exist_ok=True)
    for fmt in formats:
        mesh.export(directory / f"{name}.{fmt}")
    print(f"{name}: {len(mesh.faces)} faces, "
          f"watertight={mesh.is_watertight}, "
          f"extents={np.round(mesh.extents, 1).tolist()}")


def main() -> None:
    # Cone – rotationally symmetric, one-sided overhang.
    cone = trimesh.creation.cone(radius=30, height=100, sections=48)
    cone.apply_translation([0, 0, 0])  # cone already stands on z=0
    export(cone, "cone", ("stl", "obj", "ply"))

    # Sphere – overhangs in both directions, everywhere.
    sphere = trimesh.creation.icosphere(subdivisions=3, radius=40)
    sphere.apply_translation([0, 0, 40])
    export(sphere, "sphere")

    # Cube – prismatic, no overhangs at all (the trivial case).
    cube = trimesh.creation.box(bounds=[[0, 0, 0], [80, 80, 60]])
    export(cube, "cube")

    # Hollow cylinder – rotationally symmetric *and* hollow, so it exercises
    # the single-hole plan for bodies with a central cavity.
    ring = trimesh.creation.annulus(r_min=20, r_max=35, height=60, sections=64)
    ring.apply_translation([0, 0, 30])
    export(ring, "hollow-cylinder")

    # Hourglass – steep overhangs from both sides meeting at a narrow waist,
    # the hardest case for the dowel backing constraint.
    lower = trimesh.creation.cone(radius=35, height=50, sections=64)
    lower.apply_transform(
        trimesh.transformations.rotation_matrix(np.pi, [1, 0, 0]))
    lower.apply_translation([0, 0, 50])
    upper = trimesh.creation.cone(radius=35, height=50, sections=64)
    upper.apply_translation([0, 0, 50])
    hourglass = trimesh.boolean.union([lower, upper], engine="manifold")
    export(hourglass, "hourglass")

    # Low-poly T-Rex - blocky standing figure from rotated/tapered boxes:
    # a papercraft-style unfold target with overhangs, thin parts (arms,
    # jaw) and a long tapering tail. Stands on z=0 facing +x.
    def box(size, xyz, rot=None):
        b = trimesh.creation.box(bounds=[[0, 0, 0], size])
        b.apply_translation([-size[0] / 2, -size[1] / 2, 0])
        if rot is not None:
            angle, axis, pivot = rot
            m = trimesh.transformations.rotation_matrix(angle, axis)
            if pivot is not None:
                m[:3, 3] = pivot - (m[:3, :3] @ pivot)
            b.apply_transform(m)
        b.apply_translation(xyz)
        return b

    parts = [
        # torso: hips lower and narrower than the chest
        box([70, 38, 42], [0, 0, 55]),
        box([45, 34, 30], [-20, 0, 42]),
        box([40, 36, 46], [25, 0, 62]),
        # neck and head with snout and lower jaw
        box([18, 20, 22], [48, 0, 92], rot=(0.35, [0, 1, 0], [40, 0, 82])),
        box([34, 22, 24], [66, 0, 104]),
        box([30, 18, 12], [88, 0, 100]),
        box([28, 14, 6], [86, 0, 90]),
        # tail: three tapering segments, stepped down and back
        box([45, 22, 26], [-55, 0, 48], rot=(-0.25, [0, 1, 0], [-30, 0, 55])),
        box([45, 16, 18], [-92, 0, 34], rot=(-0.35, [0, 1, 0], [-70, 0, 40])),
        box([45, 10, 11], [-128, 0, 18], rot=(-0.45, [0, 1, 0], [-105, 0, 24])),
        # legs: thigh, shin, foot
        box([26, 18, 34], [12, 16, 28]),
        box([24, 14, 24], [18, 16, 12]),
        box([34, 16, 8], [24, 16, 4]),
        box([26, 18, 34], [12, -16, 28]),
        box([24, 14, 24], [18, -16, 12]),
        box([34, 16, 8], [24, -16, 4]),
        # tiny arms
        box([18, 8, 8], [40, 14, 70]),
        box([18, 8, 8], [40, -14, 70]),
    ]
    trex = trimesh.boolean.union(parts, engine="manifold")
    # blocky stand-in: kept under its own name because tests/t-rex now
    # holds a real scanned low-poly T-Rex (50k triangles) that this
    # generator must never overwrite
    export(trex, "t-rex-blocky")


if __name__ == "__main__":
    main()
