"""Assembly and apply cost of the sharp interpolation operator E on 3-D staggered grids.

Lagrangian points lie on a sphere of radius 0.3 in the unit box with spacing of about one
cell. Reports the number of Lagrangian points, non-zeros per row, sparse-matrix memory,
assembly time and the time for one E u + H f pair (median of repeats).

Usage: python benchmarks/bench_interpolation.py
"""
import platform
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from sharpib.interpolation import StaggeredGrid3D, interpolation_matrix, spreading_matrix, sphere_points  # noqa: E402


def median_time(fn, repeats=7):
    ts = []
    for _ in range(repeats):
        t0 = time.perf_counter(); fn(); ts.append(time.perf_counter() - t0)
    return float(np.median(ts))


def main():
    print(f"# {platform.processor() or platform.machine()}, Python {platform.python_version()}, NumPy {np.__version__}")
    print("| grid | faces (u) | Lagrangian pts | nnz/row | E memory | assemble E | apply E u + H f |")
    print("|---|---|---|---|---|---|---|")
    for n in (32, 64, 128, 256):
        g = StaggeredGrid3D(n, n, n)
        m = int(4 * np.pi * (0.3 * n) ** 2)              # about one point per cell area
        pts = sphere_points((0.5, 0.5, 0.5), 0.3, m)
        E = interpolation_matrix(g, 0, pts)
        H = spreading_matrix(g, 0, pts)
        t_asm = median_time(lambda: interpolation_matrix(g, 0, pts), 5)
        u, f = np.random.default_rng(0).standard_normal(g.size), np.random.default_rng(1).standard_normal(m)
        t_app = median_time(lambda: (E @ u, H @ f))
        mem = (E.data.nbytes + E.indices.nbytes + E.indptr.nbytes) / 2**20
        print(f"| {n}^3 | {g.size:,} | {m:,} | {E.nnz / m:.0f} | {mem:.2f} MB | {1e3 * t_asm:.2f} ms | {1e3 * t_app:.2f} ms |")


if __name__ == "__main__":
    main()
