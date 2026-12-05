# Teardrop test model

Place your teardrop prototype STL file(s) here, e.g.:

```bash
python3 slicer.py tests/teardrop/teardrop.stl --thickness 2 --output-dir out
```

Useful options for placement tests: `--holes 0` (no registration holes, parts
can be rotated freely for a denser packing) versus `--holes 2` (parts stay
aligned to the model axes so the hole positions match across layers).
