"""UGRID NetCDF net files for D-Flow FM (*_net.nc), from grid lines or from a MeshKernelPy mesh."""
from __future__ import annotations

from pathlib import Path

import numpy as np
import xarray as xr
import xugrid as xu


def axes_to_ugrid(x_coords: np.ndarray, y_coords: np.ndarray) -> xu.Ugrid2d:
    """Quadrilateral Ugrid2d of the tensor-product grid; nodes row-major (j outer, i inner), faces counter-clockwise."""
    x = np.asarray(x_coords, float)
    y = np.asarray(y_coords, float)
    nx, ny = len(x), len(y)
    if nx < 2 or ny < 2:
        raise ValueError("need at least 2 x and 2 y grid lines")
    X, Y = np.meshgrid(x, y, indexing="xy")
    i, j = np.meshgrid(np.arange(nx - 1), np.arange(ny - 1), indexing="xy")
    n0 = (j * nx + i).ravel()
    faces = np.column_stack([n0, n0 + 1, n0 + 1 + nx, n0 + nx]).astype(np.int32)
    return xu.Ugrid2d(node_x=X.ravel(), node_y=Y.ravel(), fill_value=-1, face_node_connectivity=faces)


def meshkernel_to_ugrid(mesh_or_kernel) -> xu.Ugrid2d:
    """Ugrid2d from a meshkernel.Mesh2d or a MeshKernel instance (its current mesh2d)."""
    mesh = mesh_or_kernel.mesh2d_get() if hasattr(mesh_or_kernel, "mesh2d_get") else mesh_or_kernel
    return xu.Ugrid2d.from_meshkernel(mesh)


def write_net(grid: xu.Ugrid2d, path: str | Path, crs_name: str = "Cartesian", epsg: int = 0,
              source: str = "dfm-meshbuilder (xugrid)") -> Path:
    """Write a D-Flow FM net file (UGRID-1.0, Deltares-0.10 conventions); set NetFile in the MDU to its name.

    epsg = 0 / crs_name 'Cartesian' for a local Cartesian model; give the EPSG code for projected coordinates.
    """
    path = Path(path)
    uds = xu.UgridDataset(grids=[grid]).ugrid.assign_node_coords()
    uds.attrs.update({"institution": "Deltares", "references": "http://www.deltares.nl", "source": source,
                      "history": "Mesh exported as UGRID netCDF by dfm-meshbuilder",
                      "Conventions": "CF-1.8 UGRID-1.0 Deltares-0.10"})
    uds["projected_coordinate_system"] = xr.DataArray(np.int32(epsg))
    uds["projected_coordinate_system"].attrs.update({
        "name": crs_name, "epsg": epsg, "grid_mapping_name": crs_name if epsg == 0 else "transverse_mercator",
        "longitude_of_prime_meridian": 0.0, "semi_major_axis": 6378137.0, "semi_minor_axis": 6356752.314245,
        "inverse_flattening": 298.257223563, "EPSG_code": f"EPSG:{epsg}" if epsg else "",
        "value": "value is equal to EPSG code", "proj_string": ""})
    uds.ugrid.to_netcdf(path)
    return path


def read_net(path: str | Path) -> xu.Ugrid2d:
    """Read the 2-D mesh of a net file (written here, by RGFGRID / the Delft3D FM GUI, or by D-Flow FM)."""
    uds = xu.open_dataset(path)
    grids = [g for g in uds.ugrid.grids if isinstance(g, xu.Ugrid2d)]
    if not grids:
        raise ValueError(f"{path}: no 2-D UGRID mesh (old-style NetNode_* net files: open and save once in the GUI "
                         "or convert with dfm_tools)")
    return grids[0]
