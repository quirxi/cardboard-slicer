#!/usr/bin/env python3
"""Render an STL/OBJ/PLY mesh as a shaded 3/4-view PNG.

Headless tool for README "How it works" images: takes a triangle mesh
and produces a flat-shaded preview as seen from an orbit camera
(default elevation 22 degrees, azimuth 45 degrees). Uses matplotlib's
Poly3DCollection with simple Lambertian shading, so it works without
OpenGL/pyglet.

Example:
    python3 tools/render_model.py model.stl -o docs/images/model.png
"""
from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib

matplotlib.use("Agg")  # headless rendering, no display server needed

import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import trimesh  # noqa: E402
from matplotlib.colors import LightSource  # noqa: E402
from mpl_toolkits.mplot3d.art3d import Poly3DCollection  # noqa: E402


def parse_args() -> argparse.Namespace:
    """Parse command line arguments.

    Returns:
        Parsed arguments with input path, output path and view options.
    """
    parser = argparse.ArgumentParser(
        description="Render a mesh as a shaded 3/4-view PNG.")
    parser.add_argument("input", type=Path,
                        help="Input mesh file (STL, OBJ or PLY)")
    parser.add_argument("-o", "--output", type=Path, required=True,
                        help="Output PNG file")
    parser.add_argument("--elev", type=float, default=22.0,
                        help="Camera elevation in degrees (default: 22)")
    parser.add_argument("--azim", type=float, default=45.0,
                        help="Camera azimuth in degrees (default: 45)")
    parser.add_argument("--size", type=str, default="1200x900",
                        help="Output pixel size as WIDTHxHEIGHT "
                             "(default: 1200x900)")
    parser.add_argument("--facecolor", type=str, default="#C89B62",
                        help="Base face color (default: cardboard brown)")
    return parser.parse_args()


def render_mesh(mesh: trimesh.Trimesh, out_path: Path, elev: float,
                azim: float, size: tuple[int, int],
                facecolor: str) -> None:
    """Render one mesh to a PNG with flat Lambert shading.

    Args:
        mesh: Triangle mesh to render.
        out_path: Destination PNG file.
        elev: Camera elevation in degrees.
        azim: Camera azimuth in degrees.
        size: Output (width, height) in pixels.
        facecolor: Base face color of the material.
    """
    dpi = 100.0
    fig = plt.figure(figsize=(size[0] / dpi, size[1] / dpi), dpi=dpi)
    ax = fig.add_subplot(projection="3d")

    tri = mesh.vertices[mesh.faces]
    # Lambert shading: one directional light from the camera direction,
    # plus ambient so back faces stay readable.
    light = LightSource(azdeg=azim, altdeg=elev)
    normals = mesh.face_normals
    light_dir = np.array([
        np.cos(np.radians(elev)) * np.cos(np.radians(azim)),
        np.cos(np.radians(elev)) * np.sin(np.radians(azim)),
        np.sin(np.radians(elev)),
    ])
    lam = np.clip(normals @ light_dir, 0.0, 1.0)
    base = np.array(matplotlib.colors.to_rgb(facecolor))
    ambient, diffuse = 0.45, 0.55
    rgb = np.clip(ambient * base + diffuse * lam[:, None] * base, 0.0, 1.0)

    pc = Poly3DCollection(tri, facecolors=rgb, edgecolors="none",
                          shade=False)
    ax.add_collection3d(pc)

    # Equal aspect ratio based on the model extents so the shape is not
    # distorted; leave a little padding around the model.
    ext = mesh.extents
    centre = mesh.bounds.mean(axis=0)
    span = max(ext) * 0.55
    ax.set_xlim(centre[0] - span, centre[0] + span)
    ax.set_ylim(centre[1] - span, centre[1] + span)
    ax.set_zlim(centre[2] - span, centre[2] + span)
    ax.set_box_aspect((1, 1, 1))
    ax.view_init(elev=elev, azim=azim)
    ax.set_axis_off()
    fig.subplots_adjust(left=0, right=1, bottom=0, top=1)
    fig.savefig(out_path, dpi=dpi)
    plt.close(fig)


def main() -> None:
    """Run the renderer from the command line."""
    args = parse_args()
    width, height = (int(v) for v in args.size.lower().split("x"))
    mesh = trimesh.load(args.input, force="mesh")
    out_path = args.output
    out_path.parent.mkdir(parents=True, exist_ok=True)
    render_mesh(mesh, out_path, args.elev, args.azim, (width, height),
                args.facecolor)
    print(f"Wrote {out_path} ({mesh.faces.shape[0]} faces)")


if __name__ == "__main__":
    main()
