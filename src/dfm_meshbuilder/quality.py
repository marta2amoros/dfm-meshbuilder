"""Mesh quality numbers that D-Flow FM cares about (resolution, smoothness, orthogonality)."""
from __future__ import annotations

import numpy as np
import xugrid as xu


def _face_areas(grid: xu.Ugrid2d) -> np.ndarray:
    fn = np.asarray(grid.face_node_connectivity)
    x, y = np.asarray(grid.node_x), np.asarray(grid.node_y)
    valid = fn != grid.fill_value
    idx = np.where(valid, fn, 0)
    xs, ys = x[idx], y[idx]
    nxt = np.roll(np.arange(fn.shape[1]), -1)
    # shoelace on padded polygons: close each polygon on its first node
    nv = valid.sum(axis=1)
    xs2 = np.where(valid, xs, xs[:, :1])
    ys2 = np.where(valid, ys, ys[:, :1])
    a = 0.5 * np.abs(np.sum(xs2 * ys2[:, nxt] - xs2[:, nxt] * ys2, axis=1))
    return np.where(nv >= 3, a, np.nan)


def mesh_report(grid: xu.Ugrid2d, verbose: bool = True) -> dict:
    """Counts, cell size range, neighbour area ratio (smoothness, keep <~1.4 away from deliberate jumps),
    edge aspect ratio per face, and orthogonality per interior edge: |cos| of the angle between the edge and the
    line joining the two flow nodes (triangle circumcentres, other faces centroids). 0 is perfectly orthogonal;
    D-Flow FM practice: keep below ~0.02-0.05 where the flow matters."""
    areas = _face_areas(grid)
    en = np.asarray(grid.edge_node_connectivity)
    x, y = np.asarray(grid.node_x), np.asarray(grid.node_y)
    ex, ey = x[en[:, 1]] - x[en[:, 0]], y[en[:, 1]] - y[en[:, 0]]
    elen = np.hypot(ex, ey)
    ef = np.asarray(grid.edge_face_connectivity)
    inner = (ef[:, 0] != grid.fill_value) & (ef[:, 1] != grid.fill_value)
    # flow-node positions as in D-Flow FM: circumcentres for triangles; centroids for the other faces (equal to the
    # circumcentre of rectangles; D-Flow FM uses a mass-centre/circumcentre blend for general polygons)
    fn = np.asarray(grid.face_node_connectivity)
    pos = np.array(grid.centroids, float)
    tri = (fn != grid.fill_value).sum(axis=1) == 3
    if tri.any():
        ax_, ay_ = x[fn[tri, 0]], y[fn[tri, 0]]
        bx, by, qx, qy = x[fn[tri, 1]] - ax_, y[fn[tri, 1]] - ay_, x[fn[tri, 2]] - ax_, y[fn[tri, 2]] - ay_
        d = 2 * (bx * qy - by * qx)
        b2, q2 = bx ** 2 + by ** 2, qx ** 2 + qy ** 2
        pos[tri, 0] = ax_ + (qy * b2 - by * q2) / d
        pos[tri, 1] = ay_ + (bx * q2 - qx * b2) / d
    fx, fy = pos[:, 0], pos[:, 1]
    a, b = ef[inner, 0], ef[inner, 1]
    cx, cy = fx[b] - fx[a], fy[b] - fy[a]
    ortho = np.abs(ex[inner] * cx + ey[inner] * cy) / (elen[inner] * np.hypot(cx, cy))
    ratio = np.maximum(areas[a], areas[b]) / np.minimum(areas[a], areas[b])
    fe = np.asarray(grid.face_edge_connectivity)
    fe_valid = fe != grid.fill_value
    le = np.where(fe_valid, elen[np.where(fe_valid, fe, 0)], np.nan)
    aspect = np.nanmax(le, axis=1) / np.nanmin(le, axis=1)
    nv = (np.asarray(grid.face_node_connectivity) != grid.fill_value).sum(axis=1)
    rep = dict(n_nodes=int(grid.n_node), n_edges=int(grid.n_edge), n_faces=int(grid.n_face),
               n_triangles=int((nv == 3).sum()), n_quads=int((nv == 4).sum()),
               area_min=float(np.nanmin(areas)), area_max=float(np.nanmax(areas)),
               edge_min=float(elen.min()), edge_max=float(elen.max()),
               neighbour_area_ratio_max=float(ratio.max()), neighbour_area_ratio_p99=float(np.quantile(ratio, 0.99)),
               aspect_ratio_max=float(np.nanmax(aspect)),
               orthogonality_max=float(ortho.max()), orthogonality_mean=float(ortho.mean()))
    if verbose:
        print(f"faces {rep['n_faces']} ({rep['n_quads']} quads, {rep['n_triangles']} triangles), nodes {rep['n_nodes']}")
        print(f"edge length {rep['edge_min']:.3g} .. {rep['edge_max']:.3g} m, cell area {rep['area_min']:.3g} .. "
              f"{rep['area_max']:.3g} m2")
        print(f"neighbour area ratio max {rep['neighbour_area_ratio_max']:.2f} (99% {rep['neighbour_area_ratio_p99']:.2f}),"
              f" aspect ratio max {rep['aspect_ratio_max']:.2f}, orthogonality max {rep['orthogonality_max']:.3g}")
    return rep
