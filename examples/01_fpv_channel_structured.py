"""Example 1: structured orthogonal mesh of a channel with a floating structure, plus the floater forcing files,
at three resolutions for a grid-convergence study (mesh_factor 0.5, 1, 2).

    python examples/01_fpv_channel_structured.py

Output in examples/output/fpv_channel_m<factor>/: domain.pol, domain.grd, domain_net.nc, FPV.grd,
curvi_forcing.AICE / .HICE (coverage 1, draft 0.31 m), reduce.pol, mesh.png. Use the folder contents as the
geometry inputs of a D-Flow FM model (NetFile = domain_net.nc in the MDU).
"""
from pathlib import Path

import matplotlib.pyplot as plt

from dfm_meshbuilder import RectDomain, axes_from_boxes, axes_to_ugrid, mesh_report, write_grd, write_net, write_pol
from dfm_meshbuilder.fpv import FloaterPatch

HERE = Path(__file__).resolve().parent

domain = RectDomain(0.0, -40.0, 860.0, 40.0)
floater = FloaterPatch(x0=60.0, y0=-20.0, length=500.0, width=40.0, dx=2.0, dy=8.0)
boxes = [
    # x2 (5 x 4 m): |y| <= 32 m, 5 m upstream of the floater to 145 m behind it
    floater.refinement_box(margin_x=5.0, margin_y=12.0, factor=2, wake=140.0),
    # x4 (2.5 x 2 m): over the floater width, 5 m upstream to 45 m behind it
    floater.refinement_box(margin_x=5.0, margin_y=0.0, factor=4, wake=40.0),
]

for mf in (0.5, 1.0, 2.0):
    out = HERE / "output" / f"fpv_channel_m{mf:g}"
    out.mkdir(parents=True, exist_ok=True)
    x, y = axes_from_boxes(domain, dx=10.0, dy=8.0, boxes=boxes, mesh_factor=mf)
    write_pol(out / "domain.pol", domain.corners())
    write_grd(out / "domain.grd", x, y)
    grid = axes_to_ugrid(x, y)
    write_net(grid, out / "domain_net.nc")
    floater.write_forcing_grid(out / "FPV.grd")
    floater.write_field(out / "curvi_forcing.AICE", 1.0, [0.0, 744.0], "FPV.grd")
    floater.write_field(out / "curvi_forcing.HICE", 0.31, [0.0, 744.0], "FPV.grd")
    floater.write_polygon(out / "reduce.pol")
    print(f"\nmesh factor {mf:g}: {out}")
    mesh_report(grid)

    fig, ax = plt.subplots(figsize=(12, 2.6))
    grid.plot(ax=ax, linewidth=0.25, color="k")
    ax.add_patch(plt.Polygon(floater.corners(), fill=True, alpha=0.25, color="tab:blue", label="floater"))
    ax.set(aspect="equal", xlabel="x [m]", ylabel="y [m]", title=f"mesh factor {mf:g}")
    ax.legend(loc="upper right")
    fig.savefig(out / "mesh.png", dpi=200, bbox_inches="tight")
    plt.close(fig)
