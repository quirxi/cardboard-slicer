# Pteranodon Limb (test model)

Realistic CT scan test model of a pterosaur ("flying reptile") fossil
bone - one of the passing scan models: after reduction it unfolds
cleanly, with many small nets (thin bone, several loose fragments).

- **Source:** Smithsonian Institution, National Museum of Natural
  History (Paleobiology Dept.), CC0
- **Object:** *Pteranodon ? oregonensis* Gilmore, 1928, limb
  <https://3d.si.edu/explore?edan_q=pteranodon%20oregonensis>
- **License:** CC0 1.0 (public domain), Smithsonian Open Access
  <https://www.si.edu/openaccess>

## File

`pteranodon-limb.stl` - Smithsonian Open Access 3D scan (150,000
faces), converted from GLB to binary STL. Units normalized to
real-world millimetres (180 x 72 x 64 mm).

```sh
python3 slicer.py tests/pteranodon/pteranodon-limb.stl \
    --reduce-to 400 --unfold --output-dir /tmp/pteranodon
```
