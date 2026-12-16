# teardrop_hollow test model

Place your hollow teardrop STL file(s) here (droplet lying on its side), e.g.:

```bash
python3 slicer.py tests/teardrop-hollow/teardrop_hollow.stl --thickness 5 --output-dir out --holes
```

This model is not rotationally symmetric and its cross sections are hollow
rings / C-shapes, which makes it a good stress test for:

- packing quality: rotation candidates and nesting parts into the cavity
- speed: parallel multi-start nesting with more workers (`--workers`)
- registration holes: segmented placement with overhang handling drills every
  layer the profile allows; `--hole-position` can place the dowels manually
