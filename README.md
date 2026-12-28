# Plumbing the 7-vertex torus: meshes and tightness explorer

3D models and an interactive viewer for the certified polyhedral surfaces in

> Matthew Gifford, *Plumbing the 7-vertex torus* (2026), [doi:10.5281/zenodo.24357822](https://doi.org/10.5281/zenodo.24357822).
> Programs, data and verification logs: [doi:10.5281/zenodo.24357684](https://doi.org/10.5281/zenodo.24357684).

The proofs and the exact certificates are in the paper and its dataset record. This repository only makes the surfaces easy to look at, print and reuse.

## What is here

| Path | What it is |
|---|---|
| `docs/index.html` | Interactive tightness explorer (three.js). Pick a surface, aim a direction on the sphere and see how many critical points its height function has; the paired two-torus embedding can be squeezed live from α = 0 to α = 0.3. Served by GitHub Pages from `/docs`. |
| `meshes/` | Every surface in four formats, plus `catalog.json` as an index. |
| `scripts/export_meshes.py` | Rebuilds all of `meshes/` from the dataset archive. Needs Python 3 and `numpy`. |

### The surfaces

| ID | V, E, F | Genus | Tight? | Direction cells (critical points) |
|---|---|---|---|---|
| `lee_torus` | 7, 21, 14 | 1 | Yes | 342 of 342 give 4 |
| `dimer_stacked_tight` | 11, 39, 26 | 2 | Yes (α = 3/10) | 1,336 of 1,336 give 6 |
| `dimer_unsqueezed_nontight` | 11, 39, 26 | 2 | No (α = 0, comparison) | 1,266 give 6, 60 give 8 |
| `trimer_mirrored_tight` | 12, 54, 36 | 4 | Yes | 2,604 of 2,604 give 10 |
| `trimer_onechirality_tight` | 12, 54, 36 | 4 | Yes | 2,604 of 2,604 give 10 |
| `trimer_onechirality_nontight` | 12, 54, 36 | 4 | No | 2,590 give 10, 16 give 12 |
| `diamond_tight` | 15, 69, 46 | 5 | Yes | 4,384 of 4,384 give 12 |
| `diamond_nontight` | 15, 69, 46 | 5 | No | 3,566 give 12, 782 give 14, 34 give 16 |

A surface is tight when every generic height function has exactly 2 + 2g critical points (counted with multiplicity), so the last column shows tight surfaces hitting that minimum in every cell of the direction arrangement.

### Formats in `meshes/`

- `solid/<id>_80mm.stl`: watertight binary STL, outward normals, largest side 80 mm, resting on z = 0. GitHub shows these in its 3D viewer.
- `wireframe/<id>_wireframe_80mm.stl`: printable edge skeleton (2.4 mm node spheres, 1.4 mm struts).
- `obj/<id>.obj`: the same coordinates as the JSON, with one OBJ group per torus copy.
- `json/<id>.json`: coordinates (`rawCoords` with `scale`, and `coords`), oriented faces, the torus copy of each face, the glued ports and each vertex's cyclic link.

The integer surfaces store exact coordinates (`rawCoords / scale`). The two-torus surfaces store double-precision values of the exact rational coordinates of Proposition 9.1 (error below 1e-15).

## Rebuilding the meshes

Download the dataset archive from the record above, then run:

```bash
python3 scripts/export_meshes.py --input plumbing_7vertex_torus_v1.1.zip --outdir meshes
```

`--size-mm`, `--strut-mm` and `--node-mm` change the print size, strut radius and node radius. The script runs the archive's own `code/engine.py` and `code/bridge/engine2.py` to rebuild the gluings, so use it only with the archive from the record.

## Checks done before publishing (December 28, 2026)

From the JSON files alone, with exact integer and rational arithmetic, each surface was checked for: the V, E, F and genus above; every edge on exactly two faces with a coherent orientation and no pinch points; no two triangles meeting except where they share a vertex or edge; and the critical-point count in every cell of the arrangement of planes orthogonal to the edges. All of it agrees with the table. Re-running the exporter's output stage on those surfaces gave the same STL, OBJ and JSON files as in `meshes/`, up to float rounding in one wireframe's normals.
