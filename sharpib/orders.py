"""Observed convergence orders from the recorded manufactured-solution error tables.

The tables in ``data/convergence_tables.csv`` hold the discrete L1, L2 and Linf errors of
the staggered-grid fractional-step solver for the Stokes and Navier-Stokes equations on a
triply periodic box (uniform and stretched grids). Temporal studies vary the time step on a
32^3 grid against a dt = 1e-5 reference; spatial studies refine the grid at fixed dt.
"""
from __future__ import annotations

import csv
from collections import OrderedDict
from pathlib import Path

import numpy as np

DATA = Path(__file__).resolve().parents[1] / "data"
NORMS = ("L1", "L2", "Linf")


def load_tables(path: str | Path = DATA / "convergence_tables.csv") -> "OrderedDict[tuple, dict]":
    """Return {(case, study, variable): {"refine": array, "L1": array, "L2": array, "Linf": array}}."""
    out: "OrderedDict[tuple, dict]" = OrderedDict()
    with open(path, newline="") as fh:
        for row in csv.DictReader(fh):
            key = (row["case"], row["study"], row["variable"])
            rec = out.setdefault(key, {"refine": [], **{n: [] for n in NORMS}})
            rec["refine"].append(float(row["refine"]))
            for n in NORMS:
                rec[n].append(float(row[n]))
    for rec in out.values():
        for k in rec:
            rec[k] = np.asarray(rec[k])
    return out


def load_reported(path: str | Path = DATA / "reported_orders.csv") -> dict:
    """Orders as printed in the source tables (two decimals, truncated)."""
    with open(path, newline="") as fh:
        return {(r["case"], r["study"], r["variable"]): {n: float(r[n]) for n in NORMS}
                for r in csv.DictReader(fh)}


def observed_order(h: np.ndarray, err: np.ndarray) -> float:
    """Least-squares slope of log(err) against log(h).

    For three levels with a constant refinement ratio this equals the end-point estimate
    log(e_coarse / e_fine) / log(h_coarse / h_fine).
    """
    return float(np.polyfit(np.log(h), np.log(err), 1)[0])


def order_table(tables=None) -> "OrderedDict[tuple, dict]":
    """Observed order for every (case, study, variable) and norm."""
    tables = load_tables() if tables is None else tables
    out: "OrderedDict[tuple, dict]" = OrderedDict()
    for key, rec in tables.items():
        study = key[1]
        h = rec["refine"] if study == "temporal" else 1.0 / rec["refine"]
        out[key] = {n: observed_order(h, rec[n]) for n in NORMS}
    return out
