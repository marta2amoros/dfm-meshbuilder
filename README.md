# dfm-meshbuilder

Scripted generation, refinement and export of **Delft3D FM / D-Flow FM** meshes, without the graphical interface.

Delft3D FM users build their mesh in RGFGRID or the Delft3D FM GUI. That is hard to reproduce, to vary systematically (grid-convergence studies, parameter sweeps, many model variants), and to incorporate on an HPC cluster.
`dfm-meshbuilder` does the same steps from Python or a small TOML file:

- **structured orthogonal Cartesian meshes** with grid lines clustered around a feature (a structure, a floating
  cover, a wake), with no hanging nodes and no transition cells: the refinement extends along whole grid lines;
- **systematic refinement/coarsening** of a whole mesh (`mesh_factor`) for grid-convergence (GCI) studies;
- **unstructured meshes** with [MeshKernelPy](https://github.com/Deltares/MeshKernelPy): clip a mesh to a lake or
  river outline, refine locally inside a polygon, triangulate a polygon, or **modify an existing net file**
  (made earlier, by RGFGRID or by the GUI);
- **export** to the UGRID NetCDF net file (`*_net.nc`) read by D-Flow FM, the RGFGRID `.grd` file and the domain
  polygon (`.pol`), and setting `NetFile` in the `.mdu`;
- inputs for a **floating structure** (e.g. floating PV, ice-module approach) on its own forcing grid, so the flow
  mesh can be changed without touching them;
- a **quality report**: cell sizes, neighbour size ratio (smoothness), aspect ratio and orthogonality.

It was written for, and used to build, the meshes of the floating-PV hydrodynamics study by
Amorós i Trepat et al. (in preparation), where `examples/01_fpv_channel_structured.py` at `mesh_factor = 1`
reproduces the published mesh exactly.

## Installation

```bash
git clone https://github.com/marta2amoros/dfm-meshbuilder.git
cd dfm-meshbuilder
pip install -e ".[all]"          # structured + unstructured (MeshKernelPy) + plotting
# or: conda env create -f environment.yml && conda activate dfm-meshbuilder && pip install -e .
pytest                            # 12 tests
```

The structured part needs only `numpy`, `xarray`, `xugrid` and `netCDF4`; `meshkernel` is needed only for the
`unstructured` module.

## Quick start

### 1. From a TOML file (no Python needed)

```toml
# examples/fpv_channel.toml
[domain]                       # coarse mesh
x0 = 0.0
y0 = -40.0
x1 = 860.0
y1 = 40.0
dx = 10.0
dy = 8.0

[[refine]]                     # spacing / 2 inside this box (whole grid lines)
x0 = 55.0
y0 = -32.0
x1 = 705.0
y1 = 32.0
factor = 2

[[refine]]                     # spacing / 4 over the structure
x0 = 55.0
y0 = -20.0
x1 = 605.0
y1 = 20.0
factor = 4

[output]
folder = "output/fpv_channel"
net = "domain_net.nc"          # set NetFile = domain_net.nc in the MDU (or add mdu = "model.mdu")
```

```bash
dfm-meshbuilder examples/fpv_channel.toml --plot mesh.png
dfm-meshbuilder examples/fpv_channel.toml --mesh-factor 2      # everything twice finer
```

Optional sections: `[clip] polygon = [[x, y], ...]` keeps only the mesh inside an outline, and
`[[local_refine]] polygon = [...], levels = 1` refines inside a polygon (both use MeshKernelPy).

### 2. From Python

```python
from dfm_meshbuilder import (RectDomain, RefinementBox, axes_from_boxes, axes_to_ugrid,
                             write_net, write_grd, mesh_report)

domain = RectDomain(0, -40, 860, 40)
boxes = [RefinementBox(55, -32, 705, 32, factor=2), RefinementBox(55, -20, 605, 20, factor=4)]
x, y = axes_from_boxes(domain, dx=10, dy=8, boxes=boxes, mesh_factor=1.0)
grid = axes_to_ugrid(x, y)
write_net(grid, "domain_net.nc")
write_grd("domain.grd", x, y)
mesh_report(grid)
```

Unstructured / modifying an existing model:

```python
from dfm_meshbuilder import unstructured as us, meshkernel_to_ugrid, write_net
from dfm_meshbuilder.mdu import set_netfile

mk = us.mesh_from_net("model/existing_net.nc")          # or us.rectangular_mesh(domain, 20, 20)
us.clip_to_polygon(mk, lake_outline)                    # optional
us.refine_in_polygon(mk, area_of_interest, levels=2)    # each level halves the edges
write_net(meshkernel_to_ugrid(mk), "model/refined_net.nc")
set_netfile("model/model.mdu", "refined_net.nc")        # keeps model.mdu.bak
```

## Examples

| Script | What it shows |
|---|---|
| `examples/01_fpv_channel_structured.py` | Channel with a 500 m x 40 m floating structure, mesh factors 0.5 / 1 / 2, floater forcing files, plots |
| `examples/02_lake_unstructured.py` | Irregular lake: rectangular mesh clipped to the shoreline + local refinement, and a triangular mesh |
| `examples/03_refine_existing_net.py` | Refine an existing net file inside a polygon and update the MDU |

Outputs go to `examples/output/` (not tracked by git).

## Where the functions are

| Step | Function | File |
|---|---|---|
| Domain rectangle, refinement boxes | `RectDomain`, `RefinementBox` | `src/dfm_meshbuilder/geometry.py` |
| Polygon / polyline files (.pol, .pli, .ldb) | `write_pol`, `read_pol` | `src/dfm_meshbuilder/geometry.py` |
| Graded grid lines (piecewise-constant spacing, snapped to box edges) | `build_axis_with_refinement` | `src/dfm_meshbuilder/structured.py` |
| Boxes -> x / y spacing intervals | `refinement_boxes_to_intervals` | `src/dfm_meshbuilder/structured.py` |
| Whole mesh from domain + boxes (+ `mesh_factor`) | `axes_from_boxes` | `src/dfm_meshbuilder/structured.py` |
| Split every cell of an axis | `refine_axes` | `src/dfm_meshbuilder/structured.py` |
| RGFGRID .grd | `write_grd`, `read_grd` | `src/dfm_meshbuilder/structured.py` |
| Grid lines -> UGRID quadrilateral mesh | `axes_to_ugrid` | `src/dfm_meshbuilder/ugrid_io.py` |
| D-Flow FM net file (UGRID NetCDF) | `write_net`, `read_net` | `src/dfm_meshbuilder/ugrid_io.py` |
| MeshKernel mesh -> UGRID | `meshkernel_to_ugrid` | `src/dfm_meshbuilder/ugrid_io.py` |
| Rectangular / triangular meshes, clip, local refinement, orthogonalisation | `rectangular_mesh`, `triangular_mesh_in_polygon`, `clip_to_polygon`, `refine_in_polygon`, `refine_in_polygon_casulli`, `mesh_from_net`, `mesh_from_axes`, `orthogonalize` | `src/dfm_meshbuilder/unstructured.py` |
| Floating structure forcing grid, coverage / thickness fields, polygon | `FloaterPatch` | `src/dfm_meshbuilder/fpv.py` |
| Mesh quality | `mesh_report` | `src/dfm_meshbuilder/quality.py` |
| MDU: NetFile or any key | `set_netfile`, `set_mdu_value` | `src/dfm_meshbuilder/mdu.py` |
| Command line / TOML | `dfm-meshbuilder`, `build` | `src/dfm_meshbuilder/cli.py` |

## Notes and good practice

- **Orthogonality and smoothness.** D-Flow FM defines orthogonality as the cosine of the angle between a flow link
  and a net link (ideally 0) and smoothness as the ratio of the areas of two adjacent cells (ideally 1)
  (Deltares, 2024a, Sect. 4.1). The D-Flow FM manual advises orthogonality values around 0.01, preferably lower
  (Deltares, 2024a, Sect. 6.10). The RGFGRID manual gives, as examples, 0.02-0.04 in the inner model area of
  regular grids and < 0.001 for irregular grids, adjacent grid-element length ratios preferably below 1.2 in the
  area of interest, and aspect ratios in [1, 2] unless the flow is predominantly along one of the grid lines
  (Deltares, 2024b, Sect. 5.4.7). `mesh_report` computes these quantities.
- **Structured meshes.** A mesh of rectangles is orthogonal by construction (orthogonality 0). The size jump at the
  edge of a refinement box equals the ratio of the spacings on either side. Recommendation: nest boxes (a finer
  box inside a coarser one) and avoid boxes that start on the same grid line, so the spacing changes in steps.
- **Hanging nodes.** Structured refinement creates none, because refinement extends along whole grid lines.
  Polygon refinement (`refine_in_polygon`, MeshKernelPy) connects them with transition triangles; on the
  Cartesian test meshes of this repository these triangles kept orthogonality at 0. Check `mesh_report` for
  other meshes.
- **Grid-convergence studies.** `mesh_factor` divides every spacing by the same factor while the refined regions
  stay in place, so mesh factors 0.5 / 1 / 2 give a systematic refinement with ratio 2. Celik et al. (2008)
  recommend refinement ratios greater than 1.3.
- **Computational cost.** D-Flow FM limits the time step with a maximum Courant number (`CFLMax` in the MDU).
  General trend, not a guarantee: when the time step is Courant-limited, halving the horizontal cell size
  roughly halves the time step, so a mesh twice as fine in x and y costs roughly 8 times more.
- **Coordinates.** The default is a local Cartesian system (EPSG 0), the case used with D-Flow FM so far.
  `write_net(..., epsg=..., crs_name=...)` stores another EPSG code and name, but projected coordinates have not
  been tested in D-Flow FM.

## References

- Celik, I. B., Ghia, U., Roache, P. J., Freitas, C. J., Coleman, H., and Raad, P. E. (2008). Procedure for
  estimation and reporting of uncertainty due to discretization in CFD applications. *Journal of Fluids
  Engineering*, 130(7), 078001. https://doi.org/10.1115/1.2960953
- Deltares (2024a). *D-Flow Flexible Mesh User Manual*, Delft3D FM Suite 2D3D 2024, version 2024, revision 79062.
  Deltares, Delft, The Netherlands.
- Deltares (2024b). *RGFGRID User Manual*, version 7.00, revision 78359 (Delft3D FM Suite 2024.03). Deltares,
  Delft, The Netherlands.

## Citation

If you use this code, please cite the repository (see `CITATION.cff`) and the paper it was developed for.

## Acknowledgements

Parts of this code and its documentation were developed with the assistance of Claude (Anthropic). All code was reviewed and tested by the author.

## License

MIT, see `LICENSE`. MeshKernelPy, xugrid and D-Flow FM are separate projects by Deltares with their own licences.
