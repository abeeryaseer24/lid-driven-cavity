# Lid-driven cavity

A 2D incompressible Navier-Stokes solver in C++, written from scratch and checked
against the standard lid-driven cavity results.

The problem is a square box full of fluid whose top wall slides sideways. It has
no exact solution, so solvers are usually compared with the tables published by
Ghia, Ghia and Shin in 1982.

![Centreline velocity profiles](results/profiles.png)

![Streamlines](results/streamlines.png)

## Method

- Staggered (MAC) grid, so pressure and velocity stay coupled
- Second-order central differences, convection in conservative form
- Projection method: predict the velocity, solve a Poisson equation for pressure,
  correct the velocity so it is divergence free
- Geometric multigrid for the Poisson equation (red-black Gauss-Seidel smoother,
  bilinear prolongation)
- Explicit time stepping until the largest rate of change falls below 1e-6

## Run it

```bash
make                      # build
./cavity 1000 128         # Re = 1000 on a 128 x 128 grid
make test                 # quick check against Ghia at Re = 100
pip install -r requirements.txt
make results              # all cases, tables and plots (about 8 minutes)
```

## Checked against

The full tables are in [results/validation.md](results/validation.md).

**Ghia et al., 256 x 256 grid.** Largest difference at any of their stations, with
the lid speed equal to 1:

| Re | u | v |
|---|---|---|
| 100 | 0.0050 | 0.0092 |
| 400 | 0.0024 | 0.0060 |
| 1000 | 0.0048 | 0.0171 |

**Erturk et al. (2005), Re = 1000**, computed on a much finer 601 x 601 grid:

| N | u | v |
|---|---|---|
| 32 | 0.0779 | 0.0827 |
| 64 | 0.0241 | 0.0267 |
| 128 | 0.0059 | 0.0066 |
| 256 | 0.0009 | 0.0011 |

The primary vortex strength at 256 x 256 is -0.11857, within 0.2% of their
-0.11878.

**Order of accuracy.** Comparing successive grids gives 2.08, 1.99 and 1.88 for
Re = 100, 400 and 1000, close to the 2 expected from the scheme.

## Two things I found

**Refining the grid does not always bring the answer closer to Ghia.** At
Re = 1000 the largest difference in v is 0.013 on the 128 grid and 0.017 on the
256 grid. Against Erturk's finer solution the error keeps falling over the same
step, from 0.0066 to 0.0011. Ghia's run used a 129 x 129 grid, so past that
resolution the comparison is limited by the reference.

**One published value looks wrong.** For Re = 400, Ghia's table gives
v = -0.238 at x = 0.9063. This solver gets -0.389, and the point sits well off
the curve through its neighbours (see the plot). It is left out of the Re = 400
error figures.

## Limits

- Steady flow only; Re above 1000 has not been tested
- Uniform grid, so there is no extra resolution in the corners
- The time step is explicit and gets small on fine grids
- Single thread

## References

1. U. Ghia, K. N. Ghia and C. T. Shin, "High-Re solutions for incompressible flow
   using the Navier-Stokes equations and a multigrid method," *Journal of
   Computational Physics*, vol. 48, pp. 387-411, 1982.
2. E. Erturk, T. C. Corke and C. Gokcol, "Numerical solutions of 2-D steady
   incompressible driven cavity flow at high Reynolds numbers," *International
   Journal for Numerical Methods in Fluids*, vol. 48, pp. 747-774, 2005.
   [arXiv:cs/0411047](https://arxiv.org/abs/cs/0411047)
