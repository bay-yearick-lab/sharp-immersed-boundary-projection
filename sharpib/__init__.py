"""Verification utilities for the sharp immersed boundary projection method.

``orders``         observed convergence orders from the recorded error tables.
``interpolation``  multi-linear interpolation (E) and spreading (H = -E^T) operators
                   on a staggered grid, the "sharp" coupling of the method.
"""
from .orders import load_tables, observed_order, order_table
from .interpolation import StaggeredGrid2D, StaggeredGrid3D, interpolation_matrix, spreading_matrix

__all__ = ["load_tables", "observed_order", "order_table",
           "StaggeredGrid2D", "StaggeredGrid3D", "interpolation_matrix", "spreading_matrix"]
