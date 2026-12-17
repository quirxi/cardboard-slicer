# Catalan Voussoir (test model)

Realistic scan test model. This mesh is **not watertight**: the scan has
small holes and non-manifold edges, exactly what photogrammetry output
looks like in practice. Unfolding it fails with a clean error message
(pointing at mesh repair) - which is the honest, expected behaviour and
the reason this model is in the collection.

- **Source:** The Metropolitan Museum of Art, CC0
- **Object:** Voussoir (arch stone), Object No. 472190
  <https://www.metmuseum.org/art/collection/search/472190>
- **License:** CC0 1.0 (public domain)

## File

`voussoir.stl` - the original Met GLB scan (Draco-compressed, 99,985
faces) decoded and converted to binary STL. Units normalized to
real-world millimetres (285 x 228 x 435 mm).
