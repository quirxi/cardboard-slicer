# TeardropHollow test model

Place your hollow teardrop STL file(s) here (droplet lying on its side), e.g.:

```bash
python3 slicer.py tests/teardrop-hollow/TeardropHollow.stl --thickness 5 --output-dir out --holes 2
```

This model is not rotationally symmetric and its cross sections are hollow
rings / C-shapes, which makes it a good stress test for:

- packing quality: rotation candidates and nesting parts into the cavity
- speed: parallel multi-start nesting with more workers (`--workers`)
- registration holes: the all-or-nothing hole pair search finds fewer feasible
  layers on hollow profiles; `--hole-position` can place the dowels manually
