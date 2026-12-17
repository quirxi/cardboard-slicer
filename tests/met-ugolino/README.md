# Ugolino and His Sons (test model)

Realistic scan test model. This mesh is **not watertight**: the scan has
holes and non-manifold edges, exactly what photogrammetry output looks
like in practice. Unfolding it fails with a clean error message
(pointing at mesh repair) - which is the honest, expected behaviour and
the reason this model is in the collection.

- **Source:** The Metropolitan Museum of Art, CC0
- **Object:** Jean-Baptiste Carpeaux, *Ugolino and His Sons*, Object
  No. 204812 <https://www.metmuseum.org/art/collection/search/204812>
- **License:** CC0 1.0 (public domain)

## File

`ugolino.stl` - the original Met GLB scan (Draco-compressed, 99,873
faces) decoded and converted to binary STL. Units normalized to
real-world millimetres (1502 x 1118 x 1972 mm). After reduction to a
few hundred faces the mesh splits into several loose bodies.
