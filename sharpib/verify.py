"""One-command verification: ``python -m sharpib.verify`` (or ``make verify``).

1. Recomputes every convergence order from the recorded error tables and checks it against
   the printed value (two decimals, truncated).
2. Builds the multi-linear interpolation operator E on 2-D and 3-D staggered grids and checks
   partition of unity, the compact 2^dim-point stencil, H = -E^T, exactness for linear fields
   and the second-order interpolation rate for a smooth field.
Exit status is non-zero if any check fails.
"""
from __future__ import annotations

import math
import sys

import numpy as np

from .interpolation import (StaggeredGrid2D, StaggeredGrid3D, interpolation_matrix,
                            spreading_matrix)
from .orders import NORMS, load_reported, order_table

LABEL = {"stokes_uniform": "Stokes, uniform 32^3", "navier_stokes_uniform": "Navier-Stokes, uniform 32^3",
         "navier_stokes_stretched": "Navier-Stokes, stretched 32^3", "stretched_convective": "Convective op., stretched",
         "stretched_viscous": "Viscous op., stretched"}


def truncate2(x: float) -> float:
    return math.floor(x * 100 + 1e-9) / 100


def check_orders() -> bool:
    ok = True
    orders, reported = order_table(), load_reported()
    print("Observed order of accuracy (least-squares slope of the recorded errors)")
    print(f"  {'case':31s} {'study':9s} {'var':3s} {'L1':>6s} {'L2':>6s} {'Linf':>6s}")
    for key, o in orders.items():
        good = all(abs(truncate2(o[n]) - reported[key][n]) < 1e-9 for n in NORMS)
        ok &= good
        flag = "" if good else "  MISMATCH"
        print(f"  {LABEL[key[0]]:31s} {key[1]:9s} {key[2]:3s} "
              + " ".join(f"{truncate2(o[n]):6.2f}" for n in NORMS) + flag)
    p = {k[:2]: v for k, v in orders.items() if k[2] == "p"}
    print("\nPressure (L1 / L2 / Linf):")
    for k, lab in [(("stokes_uniform", "temporal"), "Stokes, temporal"),
                   (("navier_stokes_uniform", "temporal"), "Navier-Stokes, temporal"),
                   (("stokes_uniform", "spatial"), "Stokes, spatial")]:
        print(f"  {lab:24s} " + " / ".join(f"{truncate2(p[k][n]):.2f}" for n in NORMS))
    return ok


def interpolation_rate(dim: int, ns=(16, 32, 64, 128)) -> list:
    """RMS interpolation error of a smooth periodic field at fixed off-grid points."""
    pts = np.random.default_rng(1).random((4000, dim))
    f = lambda *x: np.prod([np.sin(2 * np.pi * xi + 0.3 * (d + 1)) for d, xi in enumerate(x)], axis=0)
    errs = []
    for n in ns:
        g = StaggeredGrid2D(n, n) if dim == 2 else StaggeredGrid3D(n, n, n)
        E = interpolation_matrix(g, 0, pts)
        r = E @ f(*g.nodes(0)).ravel() - f(*pts.T)
        errs.append(float(np.sqrt(np.mean(r * r))))
    return errs


def check_interpolation() -> bool:
    ok = True
    print("\nMulti-linear interpolation operator E (sharp coupling)")
    for dim in (2, 3):
        g = StaggeredGrid2D(32, 24, 1.0, 0.75) if dim == 2 else StaggeredGrid3D(20, 16, 12, 1.0, 0.8, 0.6)
        rng = np.random.default_rng(0)
        pts = 0.2 + 0.4 * rng.random((200, dim)) * np.asarray(g.length)
        for c in range(dim):
            E = interpolation_matrix(g, c, pts)
            H = spreading_matrix(g, c, pts)
            rows = np.asarray(E.sum(axis=1)).ravel()
            nnz = np.diff(E.indptr)
            X = g.nodes(c)
            a = rng.standard_normal(dim + 1)
            lin = a[0] + sum(a[d + 1] * X[d] for d in range(dim))
            lin_err = np.max(np.abs(E @ lin.ravel() - (a[0] + pts @ a[1:])))
            u, fl = rng.standard_normal(g.size), rng.standard_normal(len(pts))
            adj = abs((E @ u) @ fl + u @ (H @ fl))
            good = (np.max(np.abs(rows - 1)) < 1e-14 and nnz.max() <= 2 ** dim
                    and lin_err < 1e-12 and adj < 1e-10 and abs(H + E.T).max() == 0)
            ok &= good
            if c == 0:
                print(f"  {dim}-D: row sums 1 to {np.max(np.abs(rows - 1)):.1e}, {nnz.max()} grid values per "
                      f"Lagrangian point, linear-field error {lin_err:.1e}, <Eu,f> + <u,Hf> = {adj:.1e}")
        e = interpolation_rate(dim)
        rates = [math.log2(e[i] / e[i + 1]) for i in range(len(e) - 1)]
        ok &= min(rates) > 1.95
        print(f"  {dim}-D: smooth-field RMS error " + ", ".join(f"{x:.2e}" for x in e)
              + "  -> rates " + ", ".join(f"{r:.2f}" for r in rates))
    return ok


def main() -> int:
    ok = check_orders()
    ok &= check_interpolation()
    print("\nVERIFY:", "PASS" if ok else "FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
