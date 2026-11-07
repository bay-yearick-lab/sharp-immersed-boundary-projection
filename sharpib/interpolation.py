"""Multi-linear interpolation and spreading operators of the sharp immersed boundary method.

Each velocity component lives on its own staggered lattice, and each lattice carries its own
set of Lagrangian points. The interpolation operator E maps face velocities to Lagrangian
points with the tensor-product hat kernel

    d(r) = 1 - |r|  for |r| < 1,   0 otherwise,

so a Lagrangian point couples only to the 2^dim corners of the staggered cell that contains
it. The spreading operator is H = -E^T, which makes the immersed boundary projection system
a symmetric saddle-point (KKT) system. Grids are periodic.
"""
from __future__ import annotations

from dataclasses import dataclass
from itertools import product

import numpy as np
import scipy.sparse as sp


@dataclass(frozen=True)
class StaggeredGrid:
    """Uniform periodic MAC grid with ``n[d]`` cells of width ``h[d]`` in direction d."""

    n: tuple
    length: tuple

    @property
    def dim(self) -> int:
        return len(self.n)

    @property
    def h(self) -> np.ndarray:
        return np.asarray(self.length, float) / np.asarray(self.n, float)

    def offsets(self, component: int) -> np.ndarray:
        """Node offset (in cells) of the ``component`` face lattice: 0 normal to the face, 1/2 along it."""
        off = np.full(self.dim, 0.5)
        off[component] = 0.0
        return off

    def nodes(self, component: int) -> list:
        """Coordinate arrays (meshgrid, 'ij' ordering) of the ``component`` face lattice."""
        off = self.offsets(component)
        axes = [(np.arange(self.n[d]) + off[d]) * self.h[d] for d in range(self.dim)]
        return np.meshgrid(*axes, indexing="ij")

    @property
    def size(self) -> int:
        return int(np.prod(self.n))


def StaggeredGrid2D(nx: int, ny: int, lx: float = 1.0, ly: float = 1.0) -> StaggeredGrid:
    return StaggeredGrid((nx, ny), (lx, ly))


def StaggeredGrid3D(nx: int, ny: int, nz: int, lx: float = 1.0, ly: float = 1.0, lz: float = 1.0) -> StaggeredGrid:
    return StaggeredGrid((nx, ny, nz), (lx, ly, lz))


def interpolation_matrix(grid: StaggeredGrid, component: int, points: np.ndarray) -> sp.csr_matrix:
    """Sparse E (n_points x n_faces): multi-linear interpolation of one velocity component.

    ``points`` has shape (n_points, dim). Row l holds the weights w^l_ij of Eq. (6.38); they are
    non-negative and sum to one.
    """
    pts = np.atleast_2d(np.asarray(points, float))
    npts, dim = pts.shape
    assert dim == grid.dim
    s = pts / grid.h - grid.offsets(component)          # position in lattice index units
    i0 = np.floor(s).astype(np.int64)
    xi = s - i0                                          # local coordinate in [0, 1)
    n = np.asarray(grid.n)
    rows, cols, vals = [], [], []
    for corner in product((0, 1), repeat=dim):
        c = np.asarray(corner)
        w = np.prod(np.where(c == 1, xi, 1.0 - xi), axis=1)
        idx = np.mod(i0 + c, n)
        cols.append(np.ravel_multi_index(idx.T, grid.n))
        rows.append(np.arange(npts))
        vals.append(w)
    E = sp.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))),
                      shape=(npts, grid.size))
    E.sum_duplicates()
    return E


def spreading_matrix(grid: StaggeredGrid, component: int, points: np.ndarray) -> sp.csr_matrix:
    """Sparse H = -E^T (n_faces x n_points): spreads Lagrangian forces to the same staggered cell."""
    return (-interpolation_matrix(grid, component, points).T).tocsr()


def circle_points(grid: StaggeredGrid, center, radius: float, spacing_cells: float = 1.0) -> np.ndarray:
    """Lagrangian points on a circle (2-D) with arc spacing ``spacing_cells`` * min(h)."""
    ds = spacing_cells * float(np.min(grid.h))
    m = max(8, int(np.ceil(2 * np.pi * radius / ds)))
    t = 2 * np.pi * (np.arange(m) + 0.5) / m
    return np.column_stack([center[0] + radius * np.cos(t), center[1] + radius * np.sin(t)])


def sphere_points(center, radius: float, m: int) -> np.ndarray:
    """``m`` nearly uniform Lagrangian points on a sphere (golden-angle spiral)."""
    k = np.arange(m) + 0.5
    z = 1 - 2 * k / m
    r = np.sqrt(1 - z * z)
    phi = np.pi * (3 - np.sqrt(5)) * k
    return np.asarray(center) + radius * np.column_stack([r * np.cos(phi), r * np.sin(phi), z])
