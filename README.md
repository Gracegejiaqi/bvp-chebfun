# Solving Boundary Value Problems with Chebfun

MATLAB/[Chebfun](https://www.chebfun.org) examples and experiments on
numerical methods for boundary value problems (BVPs): nonlinear BVPs,
BVP systems, Sturm–Liouville problems, spectral accuracy, and classical
ODE dynamics.

Course research project at Guangdong Technion – Israel Institute of
Technology, advised by Prof. Antti Rasila (Aug 2025 – Nov 2025).
The accompanying report is in [`report/`](report/).

## Requirements

- MATLAB (tested with R2024a)
- [Chebfun](https://github.com/chebfun/chebfun) on the MATLAB path

```matlab
addpath('/path/to/chebfun')
run_all          % runs every script below, saving figures to figures/
```

## Examples (`examples/`)

| Script | Problem |
| --- | --- |
| `ex01_nonlinear_bvp.m` | u'' + u' e^u = mu sin(2 pi x) with nonlinear boundary condition u'(1) + u(1)^3 = 0 |
| `ex02_nonlinear_homogeneous.m` | y'' + y^3 = 0, plus Chebyshev coefficient decay |
| `ex03_nonlinear_inhomogeneous.m` | v'' = 3v + x^2 + 10v^3 with homogeneous Dirichlet conditions |
| `ex04_bvp_system.m` | Coupled nonlinear second-order system u1''=u1 u2 + sin(pi x), u2''=-u2+u1^2 with Dirichlet conditions |
| `ex05_exact_vs_numerical.m` | y'' + 4y = 0 vs the exact solution -2cos(2x) + 10sin(2x) |
| `ex06_singular_sturm_liouville.m` | Singular Sturm–Liouville problem -(xy')' = mu x y + f(x) |
| `ex07_lorenz.m` | Lorenz attractor; sensitive dependence on initial conditions |
| `ex08_predator_prey.m` | Lotka–Volterra predator–prey dynamics and phase plane |

## Experiments (`experiments/`)

| Script | Question it answers |
| --- | --- |
| `ex09_convergence_study.m` | How fast do finite differences converge (O(h^2)) vs Chebfun's spectral collocation? |
| `ex10_sturm_liouville_eigs.m` | How accurately does `chebop/eigs` recover the eigenvalues lambda_n = n^2 of -y'' = lambda y? |
| `ex11_bratu.m` | Non-uniqueness: both solutions of the Bratu problem u'' + lambda e^u = 0 via different Newton initial guesses |
| `ex12_boundary_layer.m` | Adaptivity: how Chebfun resolves an O(epsilon) boundary layer in eps u'' + u' = 1 as eps -> 0 |

## Selected results

All numbers below are produced by the scripts in `experiments/` and written up
in [`report/main.pdf`](report/main.pdf).

- **Spectral vs. finite differences** (`ex09`): a second-order finite-difference
  scheme reaches only `4.4e-07` error at `N = 1024` (empirical order → 2.00),
  while Chebfun reaches `7.9e-14` with just **13 degrees of freedom**.
- **Sturm–Liouville eigenvalues** (`ex10`): the first six eigenvalues of
  `-y'' = lambda y` are recovered to a few parts in `1e-12` (exact: `n^2`).
- **Bratu non-uniqueness** (`ex11`): at `lambda = 1`, two solution branches are
  found from different Newton initial guesses — lower `max u = 0.1405`,
  upper `max u = 4.0915`.
- **Boundary-layer adaptivity** (`ex12`): as `eps` shrinks from `1e-1` to `1e-4`,
  Chebfun raises its degree of freedom count (23 → 488) automatically while
  keeping the error near machine precision.

## References

- T. A. Driscoll, N. Hale, L. N. Trefethen, *Chebfun Guide*, Pafnuty Publications, 2014
- L. N. Trefethen, *Approximation Theory and Approximation Practice*, SIAM, 2013
- W. E. Boyce, R. C. DiPrima, *Elementary Differential Equations and Boundary Value Problems*, Wiley
- U. M. Ascher, L. R. Petzold, *Computer Methods for Ordinary Differential Equations and Differential-Algebraic Equations*, SIAM, 1998
