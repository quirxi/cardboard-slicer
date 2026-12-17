# Sasanian Elephant Chessman (test model)

Realistic scan test model for the unfold and reduce pipelines.

- **Source:** The Metropolitan Museum of Art, CC0
- **Object:** Sasanian chess piece (elephant), Object No. 48.154.8
  <https://www.metmuseum.org/art/collection/search/324052>
- **License:** CC0 1.0 (public domain)

## File

`elephant-chessman.stl` - the original Met GLB scan (Draco-compressed,
100,000 faces) decoded and converted to binary STL. Units normalized to
real-world millimetres (91 x 40 x 75 mm). The mesh is watertight and a
single body, so the full pipeline works on the original without
reduction:

```sh
python3 slicer.py tests/met-elephant/elephant-chessman.stl \
    --reduce-to 400 --unfold --output-dir /tmp/elephant
```
