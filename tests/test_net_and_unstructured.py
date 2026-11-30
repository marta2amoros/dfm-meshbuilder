import numpy as np
import pytest

from dfm_meshbuilder import (RectDomain, RefinementBox, axes_from_boxes, axes_to_ugrid, mesh_report,
                             meshkernel_to_ugrid, read_net, write_net)
from dfm_meshbuilder.fpv import FloaterPatch
from dfm_meshbuilder.mdu import set_netfile


def test_net_roundtrip(tmp_path):
    x, y = axes_from_boxes(RectDomain(0, 0, 100, 40), 10, 8, [RefinementBox(20, 8, 60, 32, 2)])
    grid = axes_to_ugrid(x, y)
    write_net(grid, tmp_path / "a_net.nc")
    back = read_net(tmp_path / "a_net.nc")
    assert back.n_face == grid.n_face == (len(x) - 1) * (len(y) - 1)
    rep = mesh_report(back, verbose=False)
    assert rep["orthogonality_max"] < 1e-12 and rep["n_triangles"] == 0


def test_fpv_files(tmp_path):
    f = FloaterPatch(60, -20, 500, 40)
    f.write_forcing_grid(tmp_path / "FPV.grd")
    f.write_field(tmp_path / "c.AICE", 1.0, [0, 744], "FPV.grd")
    text = (tmp_path / "c.AICE").read_text()
    assert "meteo_on_curvilinear_grid" in text and text.count("TIME =") == 2
    assert (len(f.x_nodes), len(f.y_nodes)) == (251, 6)


def test_mdu(tmp_path):
    p = tmp_path / "m.mdu"
    p.write_text("[geometry]\nNetFile                           = old_net.nc   # Unstructured grid file\n")
    set_netfile(p, "new_net.nc")
    assert "NetFile                           = new_net.nc   # Unstructured grid file" in p.read_text()


meshkernel = pytest.importorskip("meshkernel")


def test_clip_and_refine(tmp_path):
    from dfm_meshbuilder import unstructured as us
    mk = us.rectangular_mesh(RectDomain(0, 0, 200, 100), 10, 10)
    n0 = meshkernel_to_ugrid(mk).n_face
    us.refine_in_polygon(mk, np.array([[50, 30], [120, 30], [120, 70], [50, 70]]), levels=1)
    g = meshkernel_to_ugrid(mk)
    assert g.n_face > n0
    write_net(g, tmp_path / "r_net.nc")
    assert read_net(tmp_path / "r_net.nc").n_face == g.n_face
    circle = np.column_stack([100 + 45 * np.cos(np.linspace(0, 2 * np.pi, 40)),
                              50 + 45 * np.sin(np.linspace(0, 2 * np.pi, 40))])
    mk2 = us.clip_to_polygon(us.rectangular_mesh(RectDomain(0, 0, 200, 100), 10, 10), circle)
    assert 0 < meshkernel_to_ugrid(mk2).n_face < n0


def test_existing_net_refine(tmp_path):
    from dfm_meshbuilder import unstructured as us
    x, y = axes_from_boxes(RectDomain(0, 0, 100, 40), 10, 8)
    write_net(axes_to_ugrid(x, y), tmp_path / "s_net.nc")
    mk = us.mesh_from_net(tmp_path / "s_net.nc")
    assert meshkernel_to_ugrid(mk).n_face == 50
