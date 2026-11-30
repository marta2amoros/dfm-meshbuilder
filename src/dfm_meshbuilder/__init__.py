"""dfm-meshbuilder: scripted (GUI-free) mesh generation and refinement for Delft3D FM / D-Flow FM.

Structured (orthogonal, Cartesian) meshes with grid-line clustering around features (no hanging nodes), unstructured
meshes and local refinement with MeshKernelPy, and export to the UGRID NetCDF net file read by D-Flow FM.

Main entry points
-----------------
geometry       RectDomain, RefinementBox, write_pol / read_pol            (domain and refinement polygons)
structured     build_axis_with_refinement, axes_from_boxes, refine_axes   (graded orthogonal grid lines)
               write_grd / read_grd                                       (RGFGRID .grd)
unstructured   rectangular_mesh, clip_to_polygon, refine_in_polygon,      (MeshKernelPy)
               triangular_mesh_in_polygon, mesh_from_net
ugrid_io       axes_to_ugrid, meshkernel_to_ugrid, write_net, read_net    (D-Flow FM *_net.nc)
fpv            FloaterPatch: forcing grid (.grd), coverage/thickness fields, reduce polygon for a floating structure
quality        mesh_report: cell sizes, neighbour size ratio, aspect ratio, orthogonality
mdu            set_mdu_value: point an MDU at the new net file
"""
from .geometry import RectDomain, RefinementBox, read_pol, write_pol
from .structured import (axes_from_boxes, build_axis_with_refinement, read_grd, refine_axes,
                         refinement_boxes_to_intervals, write_grd)
from .ugrid_io import axes_to_ugrid, meshkernel_to_ugrid, read_net, write_net
from .quality import mesh_report

__version__ = "0.1.0"

__all__ = [
    "RectDomain", "RefinementBox", "read_pol", "write_pol",
    "axes_from_boxes", "build_axis_with_refinement", "read_grd", "refine_axes", "refinement_boxes_to_intervals",
    "write_grd", "axes_to_ugrid", "meshkernel_to_ugrid", "read_net", "write_net", "mesh_report",
]
