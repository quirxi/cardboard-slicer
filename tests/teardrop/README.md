# Teardrop test model

Place your teardrop prototype STL file(s) here, e.g.:

```bash
python3 slicer.py tests/teardrop/teardrop.stl --thickness 2 --output-dir out
```

Useful options for placement tests: parts are rotated on the sheet for a denser
packing regardless of the hole setting – with `--holes 2` each part is simply
aligned onto the dowels during assembly.
