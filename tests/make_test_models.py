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


if __name__ == "__main__":
    main()
