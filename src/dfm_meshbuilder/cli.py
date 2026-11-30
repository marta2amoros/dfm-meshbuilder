"""Command line: build a mesh from a TOML configuration.

    dfm-meshbuilder examples/fpv_channel.toml                    # writes the files named in [output]
    dfm-meshbuilder examples/fpv_channel.toml --mesh-factor 2    # twice finer everywhere (grid convergence)
    dfm-meshbuilder examples/fpv_channel.toml --plot mesh.png

Configuration (see examples/*.toml):
    [domain]      x0, y0, x1, y1, dx, dy               coarse structured mesh
    [[refine]]    x0, y0, x1, y1, factor               any number of refinement boxes (whole grid lines)
    [[local_refine]] polygon = [[x, y], ...], levels   optional MeshKernel refinement inside a polygon
    [clip]        polygon = [[x, y], ...]              optional: keep only the mesh inside (lake outline)
    [output]      folder, net = "domain_net.nc", grd = "domain.grd", pol = "domain.pol", mdu = "model.mdu"
"""
from __future__ import annotations

import argparse
import sys
import tomllib
from pathlib import Path

from .geometry import RectDomain, RefinementBox, write_pol
from .quality import mesh_report
from .structured import axes_from_boxes, write_grd
from .ugrid_io import axes_to_ugrid, meshkernel_to_ugrid, write_net


def build(cfg: dict, mesh_factor: float = 1.0, base: Path = Path(".")):
    d = cfg["domain"]
    domain = RectDomain(d["x0"], d["y0"], d["x1"], d["y1"])
    boxes = [RefinementBox(b["x0"], b["y0"], b["x1"], b["y1"], b.get("factor", 2)) for b in cfg.get("refine", [])]
    x, y = axes_from_boxes(domain, d["dx"], d["dy"], boxes, mesh_factor=mesh_factor)
    out = cfg.get("output", {})
    folder = (base / out.get("folder", ".")).resolve()
    folder.mkdir(parents=True, exist_ok=True)
    unstructured = cfg.get("local_refine") or cfg.get("clip")
    if out.get("pol", "domain.pol"):
        write_pol(folder / out.get("pol", "domain.pol"), domain.corners())
    if not unstructured and out.get("grd", "domain.grd"):
        write_grd(folder / out.get("grd", "domain.grd"), x, y)       # .grd only for a purely structured mesh
    if unstructured:
        from . import unstructured as us
        mk = us.mesh_from_axes(x, y)
        if cfg.get("clip"):
            us.clip_to_polygon(mk, cfg["clip"]["polygon"])
        for r in cfg.get("local_refine", []):
            us.refine_in_polygon(mk, r["polygon"], levels=r.get("levels", 1))
        grid = meshkernel_to_ugrid(mk)
    else:
        grid = axes_to_ugrid(x, y)
    net = write_net(grid, folder / out.get("net", "domain_net.nc"))
    if out.get("mdu"):
        from .mdu import set_netfile
        set_netfile(folder / out["mdu"], net.name)
    return grid, net


def main(argv=None):
    ap = argparse.ArgumentParser(prog="dfm-meshbuilder", description=__doc__.split("\n")[0])
    ap.add_argument("config", type=Path)
    ap.add_argument("--mesh-factor", type=float, default=1.0, help="divide every spacing by this factor")
    ap.add_argument("--plot", type=Path, help="save a plot of the mesh")
    a = ap.parse_args(argv)
    cfg = tomllib.loads(a.config.read_text(encoding="utf-8"))
    grid, net = build(cfg, a.mesh_factor, a.config.parent)
    print(f"written {net}")
    mesh_report(grid)
    if a.plot:
        import matplotlib.pyplot as plt
        fig, ax = plt.subplots(figsize=(12, 3))
        grid.plot(ax=ax, linewidth=0.3, color="k")
        ax.set_aspect("equal")
        fig.savefig(a.plot, dpi=200, bbox_inches="tight")
    return 0


if __name__ == "__main__":
    sys.exit(main())
