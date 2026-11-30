import numpy as np
import pytest

from dfm_meshbuilder import (RectDomain, RefinementBox, axes_from_boxes, build_axis_with_refinement, read_grd,
                             read_pol, refine_axes, write_grd, write_pol)

DOMAIN = RectDomain(0.0, -40.0, 860.0, 40.0)
BOXES = [RefinementBox(55.0, -32.0, 705.0, 32.0, 2), RefinementBox(55.0, -20.0, 605.0, 20.0, 4)]


def test_paper_mesh_axes():
    x, y = axes_from_boxes(DOMAIN, 10.0, 8.0, BOXES)
    assert (len(x) - 1) * (len(y) - 1) == 7336
    dx = np.diff(x)
    assert np.isclose(dx[(x[:-1] >= 55) & (x[:-1] < 605)], 2.5).all()
    assert np.isclose(np.diff(y)[(y[:-1] >= -20) & (y[:-1] < 20)], 2.0).all()
    for edge in (55.0, 605.0, 705.0):
        assert np.isclose(x, edge).any()           # box edges are grid lines


@pytest.mark.parametrize("mf,cells", [(0.5, 2096), (2.0, 29232)])
def test_mesh_factor(mf, cells):
    x, y = axes_from_boxes(DOMAIN, 10.0, 8.0, BOXES, mesh_factor=mf)
    assert (len(x) - 1) * (len(y) - 1) == cells
    assert np.isclose(np.diff(x).min(), 2.5 / mf)


def test_axis_snaps_and_overlap():
    x = build_axis_with_refinement(0, 10, 3, [(2, 5, 1), (4, 6, 0.5)])
    assert x[0] == 0 and x[-1] == 10 and np.all(np.diff(x) > 0)
    assert np.isclose(np.diff(x)[(x[:-1] >= 4) & (x[:-1] < 6)], 0.5).all()   # smallest step wins
    assert all(np.isclose(x, v).any() for v in (2, 4, 5, 6))


def test_refine_axes_keeps_lines():
    x = np.array([0.0, 1.0, 3.0])
    assert np.allclose(refine_axes(x, 2), [0, 0.5, 1, 2, 3])


def test_grd_roundtrip(tmp_path):
    x, y = axes_from_boxes(DOMAIN, 10.0, 8.0, BOXES)
    write_grd(tmp_path / "d.grd", x, y)
    X, Y = read_grd(tmp_path / "d.grd")
    assert np.allclose(X[0], x) and np.allclose(Y[:, 0], y)


def test_pol_roundtrip(tmp_path):
    write_pol(tmp_path / "d.pol", DOMAIN.corners())
    (name, pts), = read_pol(tmp_path / "d.pol")
    assert name == "L001" and np.allclose(pts, DOMAIN.corners())
