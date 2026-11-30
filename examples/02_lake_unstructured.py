"""Example 2: irregular lake outline, mesh clipped to the shoreline, local refinement around a floater (MeshKernel),
and a triangular alternative. No GUI.

    python examples/02_lake_unstructured.py

Output in examples/output/lake/: lake_quad_net.nc (rectangular cells clipped to the lake, refined twice around the
floater with conforming transitions), lake_tri_net.nc (triangles), lake.pol, mesh.png.
"""
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from dfm_meshbuilder import RectDomain, mesh_report, meshkernel_to_ugrid, write_net, write_pol
from dfm_meshbuilder import unstructured as us

HERE = Path(__file__).resolve().parent
out = HERE / "output" / "lake"
out.mkdir(parents=True, exist_ok=True)

# lake outline (any closed polygon in model coordinates, e.g. read with dfm_meshbuilder.read_pol from a GIS export)
t = np.linspace(0, 2 * np.pi, 80, endpoint=False)
lake = np.column_stack([600 * np.cos(t) * (1 + 0.15 * np.sin(3 * t)), 350 * np.sin(t) * (1 + 0.1 * np.cos(2 * t))])
floater = np.array([[-150, -60], [150, -60], [150, 60], [-150, 60]], float)
around = np.array([[-220, -110], [320, -110], [320, 110], [-220, 110]], float)   # floater + wake
write_pol(out / "lake.pol", lake)

# 1) rectangular 20 m mesh over the bounding box, clipped to the lake, refined x2 around + x2 again on the floater
bb = RectDomain(lake[:, 0].min() - 20, lake[:, 1].min() - 20, lake[:, 0].max() + 20, lake[:, 1].max() + 20)
mk = us.rectangular_mesh(bb, dx=20.0, dy=20.0)
us.clip_to_polygon(mk, lake)
us.refine_in_polygon(mk, around, levels=1)
us.refine_in_polygon(mk, floater, levels=1)
quad = meshkernel_to_ugrid(mk)
write_net(quad, out / "lake_quad_net.nc")
print("quadrilateral mesh:")
mesh_report(quad)

# 2) triangular mesh of the same lake, ~25 m edges
tri = meshkernel_to_ugrid(us.triangular_mesh_in_polygon(lake, edge_length=25.0))
write_net(tri, out / "lake_tri_net.nc")
print("\ntriangular mesh:")
mesh_report(tri)

fig, axs = plt.subplots(1, 2, figsize=(13, 4))
for ax, g, name in zip(axs, (quad, tri), ("clipped + refined quads", "triangles")):
    g.plot(ax=ax, linewidth=0.2, color="k")
    ax.plot(*np.vstack([lake, lake[:1]]).T, color="tab:blue")
    ax.fill(*floater.T, alpha=0.3, color="tab:orange")
    ax.set(aspect="equal", title=name)
fig.savefig(out / "mesh.png", dpi=200, bbox_inches="tight")
