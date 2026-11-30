# dfm-meshbuilder

Scripted generation, refinement and export of **Delft3D FM / D-Flow FM** meshes, without the graphical interface.

Most Delft3D FM users build their mesh in RGFGRID or the Delft3D FM GUI. That is hard to reproduce, hard to vary
systematically (grid-convergence studies, parameter sweeps, many model variants), and impossible on an HPC cluster.
`dfm-meshbuilder` does the same steps from a few lines of Python or a small TOML file:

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

- **Orthogonality and smoothness.** D-Flow FM is most accurate on orthogonal meshes (`mesh_report` orthogonality
  ~0) whose neighbouring cells differ by a factor of at most ~1.4 in size. A structured mesh is orthogonal by
  construction. The size jump at the edge of a refinement box equals the ratio of the spacings, so nest boxes
  (factor 2 inside factor 4) for a gradual transition and stagger their edges.
- **Hanging nodes.** Structured refinement has none. Polygon refinement (`refine_in_polygon`) connects them with
  right triangles, which keeps an orthogonal Cartesian mesh orthogonal (see the docstring).
- **Grid-convergence studies.** `mesh_factor` scales every spacing while the refined regions stay where they are,
  so a series 0.5 / 1 / 2 is a systematic refinement with ratio 2 (Celik et al., 2008, J. Fluids Eng. 130, 078001).
- **Time step.** D-Flow FM chooses the time step from the Courant number (`CFLMax`), so halving the cell size
  roughly halves the time step: a twice finer 2-D mesh costs about 8x.
- **Coordinates.** `write_net(..., epsg=...)` for projected models; the default is a local Cartesian system.

## Citation

If you use this code, please cite the repository (see `CITATION.cff`) and the paper it was developed for.

## License

MIT, see `LICENSE`. MeshKernelPy, xugrid and D-Flow FM are separate projects by Deltares with their own licences.
