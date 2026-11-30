"""Structured orthogonal Cartesian meshes: graded grid lines, uniform refinement, RGFGRID .grd files.

The mesh is the tensor product of an x axis and a y axis. Each axis has piecewise-constant spacing: the coarse
spacing outside the refinement intervals, the smallest local spacing inside them, with grid lines snapped onto
every interval edge. The result is an orthogonal quadrilateral mesh without hanging nodes (D-Flow FM needs no
transition cells), with refinement that extends along whole grid lines.
"""
from __future__ import annotations

from pathlib import Path
from typing import Iterable, List, Sequence, Tuple

import numpy as np

from .geometry import DEFAULT_HEADER, RectDomain, RefinementBox

Interval = Tuple[float, float, float]        # (start, end, local spacing)


def build_axis_with_refinement(start: float, end: float, coarse_step: float,
                               refined_intervals: Sequence[Interval] = (), tol: float = 1e-9) -> np.ndarray:
    """Grid-line coordinates from start to end with spacing coarse_step, reduced to `step` inside each (a, b, step).

    Overlapping intervals: the smallest step wins. Interval edges and `end` are always grid lines (the last cell
    before an edge is shortened if the spacing does not fit). Returns a strictly increasing 1-D array.
    """
    if coarse_step <= 0 or end <= start:
        raise ValueError("need coarse_step > 0 and end > start")
    refined_intervals = sorted(refined_intervals, key=lambda t: (t[0], t[2]))
    coords, x = [start], start
    while x < end - tol:
        step = coarse_step
        for a, b, local_step in refined_intervals:
            if a - tol <= x < b - tol:
                step = min(step, local_step)
        x_candidate = x + step
        crossed = [end]
        for a, b, _ in refined_intervals:
            if x + tol < a <= x_candidate + tol:
                crossed.append(a)
            if x + tol < b <= x_candidate + tol:
                crossed.append(b)
        x_next = min([x_candidate] + crossed)
        if x_next <= x + tol:
            raise RuntimeError("axis generation stalled; check spacing and intervals")
        coords.append(x_next)
        x = x_next
    return np.array(coords, dtype=float)


def refinement_boxes_to_intervals(boxes: Iterable[RefinementBox], dx_coarse: float, dy_coarse: float
                                  ) -> Tuple[List[Interval], List[Interval]]:
    """Split refinement boxes into x intervals (x0, x1, dx/f) and y intervals (y0, y1, dy/f)."""
    x_int, y_int = [], []
    for b in boxes:
        x_int.append((b.x0, b.x1, dx_coarse / b.factor))
        y_int.append((b.y0, b.y1, dy_coarse / b.factor))
    return x_int, y_int


def axes_from_boxes(domain: RectDomain, dx: float, dy: float, boxes: Iterable[RefinementBox] = (),
                    mesh_factor: float = 1.0) -> Tuple[np.ndarray, np.ndarray]:
    """x and y grid lines of a domain with coarse spacing (dx, dy) and refinement boxes.

    mesh_factor divides every spacing (coarse and refined) with the box extents unchanged: the systematic
    refinement / coarsening of a grid-convergence study (2 = twice finer, 0.5 = twice coarser).
    """
    dxm, dym = dx / mesh_factor, dy / mesh_factor
    x_int, y_int = refinement_boxes_to_intervals(boxes, dxm, dym)
    return (build_axis_with_refinement(domain.x0, domain.x1, dxm, x_int),
            build_axis_with_refinement(domain.y0, domain.y1, dym, y_int))


def refine_axes(coords: np.ndarray, factor: int) -> np.ndarray:
    """Split every cell of an existing axis into `factor` equal cells (keeps all original grid lines)."""
    coords = np.asarray(coords, float)
    if int(factor) != factor or factor < 1:
        raise ValueError("factor must be a positive integer")
    parts = [np.linspace(a, b, int(factor) + 1)[:-1] for a, b in zip(coords[:-1], coords[1:])]
    return np.concatenate(parts + [coords[-1:]])


def write_grd(path: str | Path, x_coords: np.ndarray, y_coords: np.ndarray,
              header: Iterable[str] = DEFAULT_HEADER) -> Path:
    """Write an orthogonal grid as an RGFGRID / Delft3D-4 .grd file (M = x, N = y; Cartesian).

    Same layout as the original campaign files: all x values of a row on one line after ' ETA= j'.
    """
    path = Path(path)
    x = np.asarray(x_coords, float)
    y = np.asarray(y_coords, float)
    with path.open("w", encoding="utf-8", newline="\n") as f:
        for line in header:
            f.write(line + "\n")
        f.write(f"{len(x):7d}{len(y):7d}\n 0 0 0\n")
        for j in range(len(y)):
            f.write(f" ETA= {j + 1:4d}" + "".join(f"{v:14.6f}" for v in x) + "\n")
        for j, yv in enumerate(y):
            f.write(f" ETA= {j + 1:4d}" + f"{yv:14.6f}" * len(x) + "\n")
    return path


def read_grd(path: str | Path) -> Tuple[np.ndarray, np.ndarray]:
    """Read a .grd file (any line wrapping) -> node coordinate arrays X, Y of shape (N, M)."""
    lines = Path(path).read_text(encoding="utf-8").splitlines()
    i = 0
    while lines[i].startswith("*") or "=" in lines[i] and "ETA" not in lines[i]:
        i += 1                                       # comments and 'Coordinate System = ...' lines
    m, n = (int(v) for v in lines[i].split()[:2])
    vals = []
    for ln in lines[i + 2:]:
        vals += [float(v) for v in ln.replace("ETA=", "").split()]
    # each row starts with its ETA index: drop it
    rows, k = [], 0
    for _ in range(2 * n):
        rows.append(vals[k + 1:k + 1 + m])
        k += 1 + m
    arr = np.asarray(rows, float)
    return arr[:n], arr[n:]
