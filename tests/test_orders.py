"""The recorded error tables reproduce the printed convergence orders."""
import math

import pytest

from sharpib.orders import NORMS, load_reported, order_table

ORDERS = order_table()
REPORTED = load_reported()


@pytest.mark.parametrize("key", list(ORDERS))
def test_orders_match_printed_tables(key):
    for n in NORMS:
        assert math.floor(ORDERS[key][n] * 100 + 1e-9) / 100 == pytest.approx(REPORTED[key][n])


@pytest.mark.parametrize("case,study", [("stokes_uniform", "temporal"),
                                        ("navier_stokes_uniform", "temporal"),
                                        ("stokes_uniform", "spatial")])
def test_pressure_is_second_order(case, study):
    o = ORDERS[(case, study, "p")]
    assert o["L1"] > 1.99 and o["L2"] > 1.99 and o["Linf"] > 1.9


def test_all_velocity_components_second_order_on_uniform_grids():
    for (case, study, var), o in ORDERS.items():
        if case.endswith("uniform") and var in "uvw":
            assert min(o.values()) > 1.9
