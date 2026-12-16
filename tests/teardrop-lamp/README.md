# Teardrop test model

Place your teardrop prototype STL file(s) here, e.g.:

```bash
python3 slicer.py tests/teardrop-lamp/teardrop-lamp.stl --thickness 2 --output-dir out
```

The model is rotationally symmetric about the Z axis but not solid: 84 of the
90 layers are hollow rings. Because the body is hollow it gets two dowels per
segment – a single dowel would have to sit off-centre in the material ring and
would let the layers tilt out of the stacking plane. The holes are always
drilled inside the material ring, never inside the cavity.

Useful options for placement tests: parts are rotated on the sheet for a denser
packing regardless of the hole setting – with `--holes` each part is simply
aligned onto the dowels during assembly.
