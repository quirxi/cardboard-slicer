# White-tailed Deer Skull (test model)

Realistic scan test model of a mammal skull with mandible - one of the
passing scan models: after reduction it unfolds cleanly into a handful
of nets (complex antler-free skull with thin bone ridges).

- **Source:** Smithsonian Institution, National Museum of Natural
  History, CC0
- **Object:** White-tailed deer (*Odocoileus virginianus*), skull and
  mandible
  <https://3d.si.edu/explore?edan_q=white-tailed%20deer%20skull>
- **License:** CC0 1.0 (public domain), Smithsonian Open Access
  <https://www.si.edu/openaccess>

## File

`deer-skull.stl` - Smithsonian Open Access 3D scan (100,000 faces),
converted from GLB to binary STL. Units normalized to real-world
millimetres (92 x 133 x 238 mm).

```sh
python3 slicer.py tests/deer-skull/deer-skull.stl \
    --reduce-to 400 --unfold --output-dir /tmp/deer-skull
```
