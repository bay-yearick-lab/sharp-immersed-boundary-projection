<p align="center">
  <img src="assets/hero.png" alt="sharp-immersed-boundary-projection: staggered grid with separate u and v Lagrangian point sets and a four-node multi-linear stencil" width="100%">
</p>

# sharp-immersed-boundary-projection

[![tests](https://github.com/bay-yearick-lab/sharp-immersed-boundary-projection/actions/workflows/tests.yml/badge.svg)](https://github.com/bay-yearick-lab/sharp-immersed-boundary-projection/actions/workflows/tests.yml)
[![License: MIT](https://img.shields.io/badge/license-MIT-0F9D8A.svg)](LICENSE)
[![Fortran + PETSc](https://img.shields.io/badge/Fortran%202003-PETSc%20%2B%20MPI-3D5A80.svg)](src/ibpm)
[![Python 3.10+](https://img.shields.io/badge/python-3.10%2B-1B2A41.svg)](pyproject.toml)

Yong Yi Bay

*Research code developed at UIUC/NCSA, 2014–2016; released 2026.*

## Overview

A sharp immersed boundary projection method for the unsteady incompressible Navier-Stokes equations on a staggered (MAC) grid. Fractional-step projection methods normally deliver second-order velocity but only first-order pressure. Here the pressure converges at second order in time and in space:

| Pressure order of accuracy | L1 | L2 | L∞ |
| --- | --- | --- | --- |
| Stokes, temporal (32³, Δt = 10⁻³ to 2.5 × 10⁻⁴) | **2.01** | **2.01** | **1.96** |
| Navier-Stokes, temporal (32³) | **2.00** | **2.00** | **1.93** |
| Stokes, spatial (16³ to 64³, manufactured solution) | **2.02** | **2.01** | **1.93** |

Two ingredients carry the method:

1. **Pressure projection on staggered grids.** Higher-order incremental pressure updates rely on the discrete gradient and viscous operators commuting, which holds on collocated grids but not on staggered ones. The update is therefore written for the pressure gradient, ∇ₕp^{n+1/2} = ∇ₕp^{n-1/2} + ∇ₕφ^{n+1} − (νΔt/2) ∇²_vis ∇ₕφ^{n+1}, which is consistent with Crank-Nicolson and never needs the operators to commute. The pressure itself is recovered only when wanted, by one cell-centred Poisson solve. Normal-mode analysis of the semi-discrete Stokes problem shows this update is second order in pressure (the plain incremental update carries a spurious O(νΔt) pressure mode) and admits zeroth-order intermediate-velocity boundary conditions.
2. **Sharp boundary coupling.** The immersed boundary constraint enters a symmetric saddle-point (KKT) system with pressure and boundary force as Lagrange multipliers. The velocity-to-boundary operator E is multi-linear interpolation instead of a smoothed discrete delta function, and the force-spreading operator is H = −Eᵀ, so a boundary force reaches only the 2^d faces of the staggered cell that contains it. Each velocity component has its own set of Lagrangian points on its own staggered lattice.

The repository contains the parallel Fortran/PETSc solver module, its drivers, the recorded convergence data, and a small Python package that reproduces the headline numbers and checks the interpolation operator.

## Results

<p align="center"><img src="assets/card_pressure_convergence.png" alt="Pressure error versus time step and grid spacing" width="92%"></p>

**Figure 1.** Pressure error on a triply periodic 32³ box at T = 0.1. Left: temporal refinement against a Δt = 10⁻⁵ reference for the Stokes and Navier-Stokes equations, with slope-1 and slope-2 guides. Right: spatial refinement with a manufactured solution at fixed Δt = 10⁻³; the order estimate removes the fixed temporal error. Legend values are the measured orders.

<p align="center"><img src="assets/card_order_table.png" alt="Measured orders for u, v, w and p in L1, L2 and L-infinity" width="92%"></p>

**Figure 2.** Measured order of accuracy for every velocity component and the pressure. All 24 L1 and L2 orders on uniform grids lie between 1.96 and 2.02. The stretched-grid column uses a cubic mapping in all three directions (strength 1, 32 cells), which concentrates points at mid-domain and exercises every face-area interpolation in the divergence, gradient and viscous operators; L1 and L2 stay between 1.91 and 2.01.

| Further checks (stretched grid, 32³ to 64³) | L1 | L2 |
| --- | --- | --- |
| Convective operator, u / v / w | 1.93 / 1.93 / 1.92 | 1.95 / 1.95 / 1.94 |
| Viscous operator, u / v / w | 1.95 / 1.95 / 1.97 | 1.93 / 1.96 / 1.88 |

| Multi-linear interpolation operator E (`make verify`) | 2-D | 3-D |
| --- | --- | --- |
| Grid values per Lagrangian point | 4 | 8 |
| Row-sum (partition of unity) error | 2.2e-16 | 3.3e-16 |
| Error on a linear field | 1.1e-16 | 3.3e-16 |
| Adjoint identity ⟨Eu, f⟩ + ⟨u, Hf⟩ | 1.8e-15 | 0 |
| Interpolation order, smooth field, n = 16 to 128 | 1.97, 2.01, 2.02 | 1.98, 1.97, 2.01 |

<p align="center"><img src="assets/thesis_lagrangian_points.png" alt="Lagrangian points on the x and y staggered lattices" width="58%"></p>

**Figure 3.** Lagrangian points for a 2-D body. (a) Points on the x-staggered lattice sit at the centres of the boundary segments cut by each u cell; (b) the same for the y-staggered lattice; (c) both sets on the full MAC grid.

<p align="center"><img src="assets/thesis_bilinear_stencil.png" alt="Bilinear interpolation of u to a Lagrangian point" width="40%"></p>

**Figure 4.** Bilinear interpolation of four u faces to a boundary point u_B with local coordinates (ξ, η): u_B = (1−ξ)(1−η) u_{i−1/2,j} + ξ(1−η) u_{i+1/2,j} + (1−ξ)η u_{i−1/2,j+1} + ξη u_{i+1/2,j+1}. The spreading weights are the same numbers, so forcing stays inside this cell.

## Method

**Discretization.** Staggered MAC grid on uniform or stretched Cartesian meshes, conservative face-area-weighted divergence and gradient, symmetric viscous operator, Crank-Nicolson for both viscous and (linearized) convective terms. The cell-centred Laplacian D M⁻¹ G and the viscous operator are assembled as PETSc matrices; the full gradient and divergence are block (MatNest) operators over the three face lattices, each block verified against manufactured solutions.

**Fractional step (one Crank-Nicolson step).**

1. Approximate block-LU factorization of the momentum operator A: a forward sweep solves only the three diagonal blocks (δV/Δt + M_ii) for u, v, w in turn, then a backward sweep removes the off-diagonal coupling. The factorization error is O(Δt²), and only the diagonal blocks are ever inverted.
2. Pressure Poisson equation for φ^{n+1} on the cell centres, solved with conjugate gradients (PETSc KSP) with the constant null space removed.
3. Projection of the intermediate velocity onto the divergence-free space.
4. Pressure-gradient update: incremental, or with the viscous correction above (runtime switch).

**Immersed boundary projection.** Adding the no-slip constraint E u^{n+1} = u_B gives the 3 × 3 saddle-point system [A, G, −H; D, 0, 0; E, 0, 0] for (u, φ, f). With D = −Gᵀ and H = −Eᵀ it is a KKT system, and the same approximate LU factorization reduces it to one coupled solve for (φ, f) per step followed by a velocity update. The incremental multiplier updates extend to the boundary force: H f^{n+1/2} = H f^{n-1/2} + H ϕ^{n+1} − (νΔt/2) L M⁻¹ H ϕ^{n+1}.

**Verification.** Manufactured solutions for every discrete operator (divergence, gradient, convective, viscous, cell-centred Laplacian), temporal studies against a fine-step reference, and spatial studies with the temporal error eliminated by three-level differencing. A hand-written BiCGSTAB with block-Jacobi preconditioning (inner Krylov solves on each diagonal block) is tested on a 2 × 2 block system with skew-transposed off-diagonal blocks.

## Where things live

| Component | File |
| --- | --- |
| Solver state, multipliers, pressure-update switch | [`src/types/ibpm_types.f90`](src/types/ibpm_types.f90), [`src/ibpm/ibpm.f90`](src/ibpm/ibpm.f90) |
| Divergence, gradient, convective term, face areas | [`src/ibpm/spatial_operator.f90`](src/ibpm/spatial_operator.f90) (`divergence`, `gradient`, `convective_grad`, `face_area_init`) |
| Assembled block gradient / divergence / viscous operators (MatNest) | [`src/ibpm/spatial_operator.f90`](src/ibpm/spatial_operator.f90) (`assemble_zero_gradient`, `assemble_one_gradient`, `assemble_two_divergence`) |
| Approximate block-LU momentum solve | [`src/ibpm/time_integrator.f90`](src/ibpm/time_integrator.f90) (`invert_L11/22/33`, `update_v`, `update_u`) |
| Crank-Nicolson fractional step driver | [`src/ibpm/time_integrator.f90`](src/ibpm/time_integrator.f90) (`cn_step`) |
| Viscous-corrected and incremental pressure-gradient updates | [`src/ibpm/time_integrator.f90`](src/ibpm/time_integrator.f90) (`update_final_pres`, `update_orig_final_pres`) |
| Pressure Poisson solve (CG, null space), pressure recovery | [`src/ibpm/pressure.f90`](src/ibpm/pressure.f90) (`find_phi`), `find_final_pressure` |
| Block-Jacobi-preconditioned BiCGSTAB for 2 × 2 block systems | [`src/ibpm/bicgstab.f90`](src/ibpm/bicgstab.f90) |
| Manufactured solutions and error norms | [`src/ibpm/exactsolution.f90`](src/ibpm/exactsolution.f90), [`src/ibpm/mms.f90`](src/ibpm/mms.f90) |
| Solver driver and input deck | [`examples/ibpm/`](examples/ibpm) |
| Scalar diffusion driver (implicit viscous solve check) | [`examples/diffusion/`](examples/diffusion) |
| Multi-linear E and H = −Eᵀ (reference implementation) | [`sharpib/interpolation.py`](sharpib/interpolation.py) |
| Convergence data and order estimates | [`data/`](data), [`sharpib/orders.py`](sharpib/orders.py) |
| One-command verification | [`sharpib/verify.py`](sharpib/verify.py) |
| Numerical tests | [`tests/`](tests) |
| Interpolation operator benchmark | [`benchmarks/`](benchmarks) |
| Figure script | [`tools/make_readme_assets.py`](tools/make_readme_assets.py) |

## Building and reproducing

**Verification (Python, under a second on a laptop).**

```bash
pip install -e ".[test,figures]"     # numpy, scipy (+ pytest, matplotlib)
make verify                          # recompute all orders, check the interpolation operator
make test                            # 36 pytest checks
make bench                           # E / H assembly and apply timings
make figures                         # rebuild assets/ from data/
```

Expected tail of `make verify`:

```
Pressure (L1 / L2 / Linf):
  Stokes, temporal         2.01 / 2.01 / 1.96
  Navier-Stokes, temporal  2.00 / 2.00 / 1.93
  Stokes, spatial          2.02 / 2.01 / 1.93

Multi-linear interpolation operator E (sharp coupling)
  2-D: row sums 1 to 2.2e-16, 4 grid values per Lagrangian point, linear-field error 1.1e-16, <Eu,f> + <u,Hf> = 1.8e-15
  2-D: smooth-field RMS error 1.32e-02, 3.38e-03, 8.42e-04, 2.08e-04  -> rates 1.97, 2.01, 2.02
  3-D: row sums 1 to 3.3e-16, 8 grid values per Lagrangian point, linear-field error 3.3e-16, <Eu,f> + <u,Hf> = 0.0e+00
  3-D: smooth-field RMS error 1.38e-02, 3.50e-03, 8.93e-04, 2.22e-04  -> rates 1.98, 1.97, 2.01

VERIFY: PASS
```

**Fortran solver.** `src/ibpm` is the immersed boundary solver module of a larger parallel finite-volume framework, which supplies the grid, I/O, timing and parallel-decomposition modules and the `IB_*` error-checking macros. It builds as a subdirectory of that framework with CMake, a Fortran 2003 compiler with the C preprocessor, MPI and PETSc ≥ 3.6 (DMDA, KSP, MatNest, DMComposite). The driver in `examples/ibpm` runs the triply periodic convergence cases (`ibpmdriver.ini` sets a 32³ periodic box); PETSc solver options are passed on the command line, e.g. `-ksp_type cg -pc_type jacobi`.

## Citation

```bibtex
@mastersthesis{bay2016sharp,
  author = {Bay, Yong Yi},
  title  = {Application of Pressure-Projection Algorithms to a Sharp Projection
            Immersed Boundary Method for the Incompressible {N}avier-{S}tokes Equations},
  type   = {M.S. thesis},
  year   = {2016}
}
```

## License

MIT. See [LICENSE](LICENSE).
