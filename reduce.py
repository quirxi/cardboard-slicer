#!/usr/bin/env python3
"""Reduce the number of faces of a mesh (low-poly conversion).

Standalone module behind the ``--reduce-faces`` CLI flag, kept separate
from the slicing/interlock/unfold modes so it can be reused directly
(e.g. by a GUI or in combination with ``--unfold`` later).
"""
from __future__ import annotations

from pathlib import Path

import numpy as np
import trimesh

import slicer

# gettext placeholder, replaced by _setup_lang() at the entry point (same
# pattern as unfold.py/interlock.py - see interlock.py for the __main__
# dual-import rationale)
_ = str


def _setup_lang(lang: str | None) -> None:
    """Install the translator into slicer AND this module (same catalog)."""
    slicer.setup_i18n(lang)
    global _
    _ = slicer._


class ReductionError(Exception):
    """Raised when the requested reduction cannot be performed."""


def simplify_mesh(mesh: trimesh.Trimesh,
                  target_pct: float) -> trimesh.Trimesh:
    """Reduce a mesh to ``target_pct`` percent of its original faces.

    Uses fast-simplification (quadric error metrics), which preserves
    shape-defining edges best while collapsing flat regions first.

    Args:
        mesh: Input triangle mesh.
        target_pct: Target face count in percent of the original;
            ``10`` keeps 10 % of the faces. Must be in (0, 100].

    Returns:
        The simplified mesh. For a target that is not below the
        original face count, a copy of the input is returned.

    Raises:
        ReductionError: If fast-simplification is not installed.
    """
    n = len(mesh.faces)
    target = max(4, int(round(n * target_pct / 100.0)))
    return simplify_to_count(mesh, target)


def simplify_to_count(mesh: trimesh.Trimesh,
                      target_count: int) -> trimesh.Trimesh:
    """Reduce a mesh to at most ``target_count`` faces (absolute count).

    Same algorithm as :func:`simplify_mesh`, but the goal is an exact
    face count instead of a percentage - handy when the papercraft
    budget (a few hundred faces) is known up front.

    Args:
        mesh: Input triangle mesh.
        target_count: Absolute target face count; must be >= 4 (a
            closed mesh cannot have fewer faces).

    Returns:
        The simplified mesh. For a target that is not below the
        original face count, a copy of the input is returned.

    Raises:
        ReductionError: If fast-simplification is not installed.
    """
    n = len(mesh.faces)
    target = max(4, int(target_count))
    if target >= n:
        return mesh.copy()
    try:
        import fast_simplification
    except ImportError as exc:  # pragma: no cover - environment guard
        raise ReductionError(
            "fast-simplification is required for --reduce-faces: "
            "pip install fast-simplification") from exc
    pts, faces = fast_simplification.simplify(
        np.asarray(mesh.vertices, dtype=np.float32),
        np.asarray(mesh.faces, dtype=np.int64),
        target_count=target)[:2]
    # process=False: keep the simplifier's welding; re-welding would
    # change the topology it just carefully produced.
    return trimesh.Trimesh(pts, faces, process=False)


def output_path(args, input_path: Path, tag: str) -> Path:
    """Compute the output file path for a reduced model.

    Args:
        args: Parsed CLI arguments; ``slicer.main`` sets
            ``args._explicit_outdir`` when ``--output-dir`` was given.
        input_path: Path of the input mesh.
        tag: Name suffix core, e.g. ``"10pct"`` (percent mode) or
            ``"500f"`` (absolute count mode).

    Returns:
        ``--model`` if given, else ``<output-dir>/<stem>-<tag>.stl``
        when ``--output-dir`` was passed explicitly, else
        ``<input-dir>/<stem>-<tag>.stl``.
    """
    stem = input_path.stem
    name = f"{stem}-{tag}.stl"
    if args.model is not None:
        return args.model
    if getattr(args, "_explicit_outdir", False):
        args.output_dir.mkdir(parents=True, exist_ok=True)
        return args.output_dir / name
    return input_path.parent / name


def run(args) -> None:
    """Run the standalone face reduction from the CLI.

    Args:
        args: Parsed arguments (``input``, ``reduce_faces``, optional
            ``model``/``output_dir``).
    """
    reduce_to_file(args)


def reduce_to_file(args) -> Path:
    """Reduce ``args.input`` and write it.

    Shared by the standalone ``--reduce-faces``/``--reduce-to`` modes
    and the ``--unfold --reduce-faces``/``--unfold --reduce-to``
    combinations (where unfold then works on the written low-poly
    mesh). The target is either a percentage of the original faces
    (``args.reduce_faces``) or an absolute face count
    (``args.reduce_to``); exactly one of them is set.

    Args:
        args: Parsed arguments (``input``, ``reduce_faces`` xor
            ``reduce_to``, optional ``model``/``output_dir``).

    Returns:
        The path of the written reduced mesh.
    """
    _setup_lang(args.lang)

    # --scale / --height are honoured too: reducing happens in the
    # (optionally scaled) model frame the other modes work in.
    mesh = slicer.load_mesh(args.input, args.scale, args.height)
    n_orig = len(mesh.faces)
    was_watertight = bool(mesh.is_watertight)
    if args.reduce_to is not None:
        reduced = simplify_to_count(mesh, args.reduce_to)
        tag = f"{args.reduce_to}f"
        detail = _("{n} faces target").format(n=args.reduce_to)
    else:
        reduced = simplify_mesh(mesh, args.reduce_faces)
        tag = f"{'%g' % args.reduce_faces}pct"
        detail = _("{pct:g} % target").format(pct=args.reduce_faces)
    n_new = len(reduced.faces)
    actual_pct = 100.0 * n_new / n_orig

    out_path = output_path(args, Path(args.input), tag)
    reduced.export(out_path)

    print(_("Reduced {name}: {a} -> {b} faces "
            "({detail}, {actual:.1f} % of the original).")
          .format(name=Path(args.input).name, a=n_orig, b=n_new,
                  detail=detail, actual=actual_pct))
    print(_("Written: {path}").format(path=out_path))
    if was_watertight and not reduced.is_watertight:
        print(_("WARNING: the original mesh was watertight, the reduced "
                "mesh is not - aggressive reductions can open the "
                "surface."))
    elif not reduced.is_watertight:
        print(_("WARNING: the reduced mesh is not watertight."))
    return out_path
