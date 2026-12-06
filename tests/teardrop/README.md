# Teardrop test model

Place your teardrop prototype STL file(s) here, e.g.:

```bash
python3 slicer.py tests/teardrop/teardrop.stl --thickness 2 --output-dir out
```

The model is rotationally symmetric about the Z axis but not solid: 84 of the
90 layers are hollow rings, so the automatic placement drills a single
off-centre hole per segment inside the material ring (which also locks the
rotation), never inside the cavity.

Useful options for placement tests: parts are rotated on the sheet for a denser
packing regardless of the hole setting – with `--holes` each part is simply
aligned onto the dowels during assembly.
