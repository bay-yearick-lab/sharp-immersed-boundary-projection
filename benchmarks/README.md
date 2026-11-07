# Benchmarks

`bench_interpolation.py` times the sharp interpolation operator E (and its transpose H = -E^T)
on 3-D periodic staggered grids, with Lagrangian points on a sphere of radius 0.3 spaced at
about one cell. Each Lagrangian point couples to exactly 8 face values, so the operator
memory grows with the number of boundary points, not with the grid.

```bash
make bench        # python benchmarks/bench_interpolation.py
```

Intel Core Ultra 7 265F, Python 3.14, NumPy 2.5, SciPy sparse CSR (single thread), median of repeats:

| grid | faces (u) | Lagrangian pts | nnz/row | E memory | assemble E | apply E u + H f |
|---|---|---|---|---|---|---|
| 32^3 | 32,768 | 1,158 | 8 | 0.11 MB | 0.52 ms | 0.04 ms |
| 64^3 | 262,144 | 4,632 | 8 | 0.44 MB | 2.12 ms | 0.25 ms |
| 128^3 | 2,097,152 | 18,529 | 8 | 1.77 MB | 6.28 ms | 3.06 ms |
| 256^3 | 16,777,216 | 74,119 | 8 | 7.07 MB | 28.49 ms | 26.04 ms |

At 256^3 the apply time is dominated by writing the 16.8M-entry spread vector H f.
