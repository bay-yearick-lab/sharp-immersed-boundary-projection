"""Properties of the multi-linear interpolation (E) and spreading (H = -E^T) operators."""
import numpy as np
import pytest

from sharpib.interpolation import StaggeredGrid2D, StaggeredGrid3D, interpolation_matrix, spreading_matrix
from sharpib.verify import interpolation_rate

GRIDS = [StaggeredGrid2D(17, 11, 1.0, 0.6), StaggeredGrid3D(9, 8, 7, 1.0, 0.9, 0.7)]


def random_points(g, m=300, seed=0):
    return np.random.default_rng(seed).random((m, g.dim)) * np.asarray(g.length)


@pytest.mark.parametrize("g", GRIDS, ids=["2d", "3d"])
def test_partition_of_unity_and_compact_stencil(g):
    for c in range(g.dim):
        E = interpolation_matrix(g, c, random_points(g))
        assert np.allclose(E.sum(axis=1), 1.0, atol=1e-14)
        assert E.min() >= 0.0
        assert np.diff(E.indptr).max() <= 2 ** g.dim


@pytest.mark.parametrize("g", GRIDS, ids=["2d", "3d"])
def test_stencil_stays_in_containing_staggered_cell(g):
    pts = random_points(g, 50, 3)
    for c in range(g.dim):
        E = interpolation_matrix(g, c, pts).tocoo()
        X = [x.ravel() for x in g.nodes(c)]
        for r, col in zip(E.row, E.col):
            for d in range(g.dim):
                dist = abs(X[d][col] - pts[r, d])
                dist = min(dist, g.length[d] - dist)
                assert dist <= g.h[d] + 1e-12


@pytest.mark.parametrize("g", GRIDS, ids=["2d", "3d"])
def test_exact_for_linear_fields(g):
    rng = np.random.default_rng(2)
    pts = 0.25 * np.asarray(g.length) + 0.5 * rng.random((100, g.dim)) * np.asarray(g.length)
    for c in range(g.dim):
        X = g.nodes(c)
        a = rng.standard_normal(g.dim + 1)
        field = a[0] + sum(a[d + 1] * X[d] for d in range(g.dim))
        E = interpolation_matrix(g, c, pts)
        assert np.allclose(E @ field.ravel(), a[0] + pts @ a[1:], atol=1e-12)


@pytest.mark.parametrize("g", GRIDS, ids=["2d", "3d"])
def test_spreading_is_negative_transpose(g):
    pts = random_points(g)
    rng = np.random.default_rng(4)
    for c in range(g.dim):
        E, H = interpolation_matrix(g, c, pts), spreading_matrix(g, c, pts)
        assert abs(H + E.T).max() == 0
        u, f = rng.standard_normal(g.size), rng.standard_normal(len(pts))
        assert abs((E @ u) @ f + u @ (H @ f)) < 1e-10


@pytest.mark.parametrize("dim", [2, 3])
def test_second_order_interpolation(dim):
    e = interpolation_rate(dim, ns=(16, 32, 64))
    rates = np.log2(np.array(e[:-1]) / np.array(e[1:]))
    assert np.all(rates > 1.9)
