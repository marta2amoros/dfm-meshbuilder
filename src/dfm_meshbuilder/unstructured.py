"""Unstructured meshes and local refinement with MeshKernelPy (Deltares), without the Delft3D FM GUI.

Typical workflows:
  rectangular_mesh(domain, dx, dy)  -> clip_to_polygon(mk, lake)  -> refine_in_polygon(mk, area, levels=2)
  triangular_mesh_in_polygon(polygon, edge_length)
  mesh_from_net("existing_net.nc")  -> refine_in_polygon(...)          (modify a mesh made earlier / in the GUI)
then ugrid_io.write_net(meshkernel_to_ugrid(mk), "new_net.nc").

Polygon refinement splits the faces inside the polygon (each level halves the edges) and connects the hanging nodes
with transition triangles. On an orthogonal Cartesian mesh these are right triangles whose circumcentres (the
D-Flow FM flow nodes) lie on the shared edges, so the mesh stays orthogonal; the price is a 2:1 (area 4:1) size
jump at the transition. Check mesh_report(...) and, on curved or irregular meshes, run orthogonalize(mk).
"""
from __future__ import annotations

from pathlib import Path

import numpy as np

try:
    import meshkernel as mkp
except ImportError as e:                      # pragma: no cover
    raise ImportError("the unstructured module needs MeshKernelPy: pip install meshkernel") from e

from .geometry import RectDomain


def _geometry(polygon) -> "mkp.GeometryList":
    pts = np.asarray(polygon, float)
    if not np.allclose(pts[0], pts[-1]):
        pts = np.vstack([pts, pts[:1]])           # MeshKernel polygons are closed
    return mkp.GeometryList(x_coordinates=pts[:, 0].copy(), y_coordinates=pts[:, 1].copy())


def new_kernel() -> "mkp.MeshKernel":
    return mkp.MeshKernel(projection=mkp.ProjectionType.CARTESIAN)


def rectangular_mesh(domain: RectDomain, dx: float, dy: float, angle: float = 0.0,
                     mk: "mkp.MeshKernel | None" = None) -> "mkp.MeshKernel":
    """Uniform rectangular mesh over the domain (rotated by `angle` degrees about its origin), as mesh2d."""
    mk = mk or new_kernel()
    params = mkp.MakeGridParameters(num_columns=int(round(domain.width / dx)), num_rows=int(round(domain.height / dy)),
                                    angle=angle, origin_x=domain.x0, origin_y=domain.y0,
                                    block_size_x=dx, block_size_y=dy)
    mk.curvilinear_compute_rectangular_grid(params)
    mk.curvilinear_convert_to_mesh2d()
    return mk


def mesh_from_axes(x_coords, y_coords, mk: "mkp.MeshKernel | None" = None) -> "mkp.MeshKernel":
    """Load a graded structured mesh (structured.axes_from_boxes) into MeshKernel, e.g. to refine it further locally."""
    from .ugrid_io import axes_to_ugrid
    return _set_from_ugrid(axes_to_ugrid(x_coords, y_coords), mk)


def mesh_from_net(path: str | Path, mk: "mkp.MeshKernel | None" = None) -> "mkp.MeshKernel":
    """Load the 2-D mesh of an existing net file into MeshKernel (to refine, clip or check it)."""
    from .ugrid_io import read_net
    return _set_from_ugrid(read_net(path), mk)


def _set_from_ugrid(grid, mk=None):
    mk = mk or new_kernel()
    edges = np.asarray(grid.edge_node_connectivity, dtype=np.int32).ravel()
    mk.mesh2d_set(mkp.Mesh2d(node_x=np.asarray(grid.node_x, float), node_y=np.asarray(grid.node_y, float),
                             edge_nodes=edges))
    return mk


def clip_to_polygon(mk: "mkp.MeshKernel", polygon, keep: str = "inside") -> "mkp.MeshKernel":
    """Delete the faces outside (keep='inside') or inside (keep='outside') a polygon, e.g. a lake outline or an
    island. Faces cut by the polygon edge are removed too (INSIDE_AND_INTERSECTED)."""
    invert = keep == "inside"
    mk.mesh2d_delete(_geometry(polygon), mkp.DeleteMeshOption.INSIDE_AND_INTERSECTED, invert)
    return mk


def refine_in_polygon(mk: "mkp.MeshKernel", polygon, levels: int = 1, min_edge_size: float = 0.1,
                      smoothing_iterations: int = 0) -> "mkp.MeshKernel":
    """Refine the faces inside a polygon `levels` times (each level halves the edge length), hanging nodes
    connected. Use it to refine around a structure, along a wake or near a shoreline."""
    params = mkp.MeshRefinementParameters(refine_intersected=False, use_mass_center_when_refining=False,
                                          min_edge_size=min_edge_size,
                                          refinement_type=mkp.RefinementType.REFINEMENT_LEVELS,
                                          connect_hanging_nodes=True, max_refinement_iterations=int(levels),
                                          smoothing_iterations=smoothing_iterations)
    mk.mesh2d_refine_based_on_polygon(_geometry(polygon), params)
    return mk


def refine_in_polygon_casulli(mk: "mkp.MeshKernel", polygon, levels: int = 1) -> "mkp.MeshKernel":
    """Casulli-type refinement inside a polygon (MeshKernel >= 5): splits quads into 4 and builds the transition
    with mostly quadrilaterals. Each level halves the edge length. On orthogonal Cartesian meshes the transition
    quads are NOT orthogonal (orthogonality ~0.4 in the tests), whereas refine_in_polygon connects the hanging nodes
    with right triangles whose circumcentres lie on the shared edges (orthogonality ~0): prefer refine_in_polygon
    there, and always check mesh_report()."""
    for _ in range(int(levels)):
        mk.mesh2d_casulli_refinement_on_polygon(_geometry(polygon))
    return mk


def triangular_mesh_in_polygon(polygon, edge_length: float | None = None,
                               mk: "mkp.MeshKernel | None" = None) -> "mkp.MeshKernel":
    """Triangular mesh filling a polygon. The polygon is first resampled so that its segments are about
    edge_length long (None: use the polygon vertices as they are)."""
    mk = mk or new_kernel()
    pts = np.asarray(polygon, float)
    if not np.allclose(pts[0], pts[-1]):
        pts = np.vstack([pts, pts[:1]])
    if edge_length:
        out = []
        for a, b in zip(pts[:-1], pts[1:]):
            n = max(1, int(np.ceil(np.hypot(*(b - a)) / edge_length)))
            out += [a + (b - a) * k / n for k in range(n)]
        pts = np.vstack(out + [out[0]])
    mk.mesh2d_make_triangular_mesh_from_polygon(_geometry(pts))
    return mk


def orthogonalize(mk: "mkp.MeshKernel", polygon=None, outer_iterations: int = 2, inner_iterations: int = 25,
                  orthogonalization_to_smoothing_factor: float = 0.975) -> "mkp.MeshKernel":
    """Improve orthogonality (MeshKernel orthogonalisation; land boundaries not used). Optional selecting polygon."""
    params = mkp.OrthogonalizationParameters(outer_iterations=outer_iterations,
                                             boundary_iterations=25, inner_iterations=inner_iterations,
                                             orthogonalization_to_smoothing_factor=orthogonalization_to_smoothing_factor)
    args = [mkp.ProjectToLandBoundaryOption.DO_NOT_PROJECT_TO_LANDBOUNDARY, params, mkp.GeometryList()]
    if polygon is not None:
        args.append(_geometry(polygon))
    mk.mesh2d_compute_orthogonalization(*args)
    return mk
