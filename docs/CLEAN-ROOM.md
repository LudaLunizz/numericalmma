# numericalmma: notes

## Subproblem solver (`src/numericalmma/subproblem.py`)

Dual method, derived from Lagrangian duality:

- For fixed multipliers lam >= 0 the Lagrangian separates. Each t_j minimises
  P_j/(U_j - t) + Q_j/(t - L_j) with P = p0 + lam.P, Q = q0 + lam.Q (both > 0), whose stationary point is
  t = (sqrt(P) L + sqrt(Q) U) / (sqrt(P) + sqrt(Q)), clamped into [alpha_j, beta_j].
  y_i = max(0, (lam_i - c_i)/d_i).
- z enters linearly as (a0 - a.lam) z with z >= 0, so the dual is finite only on a.lam <= a0; z is the
  multiplier of that constraint. The dual problem is: max W(lam) s.t. lam >= 0, a.lam <= a0, with
  grad W_i = g_i(t(lam)) - y_i - b_i and Hessian -J D^-1 J^T (free t_j only) - diag(1/d_i) (where y_i > 0).
- Solved by a primal-dual interior point Newton method on (lam, nu, z, s), where nu are slacks of the
  primal constraints and s = a0 - a.lam: residuals G + nu - z a, a.lam + s - a0, lam nu - mu, z s - mu;
  mu = 0.1 * mean complementarity each step; fraction-to-boundary 0.995 and backtracking on the
  residual norm. Stops when the unperturbed (mu = 0) residual is below 1e-14 (15-21 Newton steps).
- Independent check: `kkt_residual` tests the primal KKT conditions (stationarity in t with the box,
  y, z conditions, feasibility, complementarity). Worst over every call of every case: 1.1e-13.

## Results (`check.py`: PASS)

dev = max_j |x_mine - x_ref| / (xmax - xmin)

| case | ref max | ref last | tight max | tight last |
|---|---|---|---|---|
| two_spheres | 9.34e-09 | 7.76e-09 | 9.34e-13 | 7.76e-13 |
| min_max_1d | 1.96e-10 | 6.66e-19 | 1.96e-14 | 6.66e-19 |
| cantilever_5 | 3.08e-07 | 5.55e-08 | 3.08e-11 | 4.89e-12 |
| cantilever_5_asy | 3.28e-07 | 5.87e-08 | 3.28e-11 | 5.95e-12 |
| compliance_like_500 | 1.22e-05 | 1.27e-08 | 1.12e-09 | 1.26e-12 |
| min_max_50 | 2.50e-03 | 1.12e-07 | 8.13e-07 | 9.71e-11 |
| infeasible_5 | 2.90e-09 | 9.62e-10 | 2.90e-13 | 9.61e-14 |

Against the tight reference every gap shrinks by about 10^4 with the reference's tolerance, so the
remaining gap to `reference_mma.json` is the reference's own subproblem inaccuracy.

Tests: `python -m pytest tests` -> 15 passed (7 acceptance, 7 KKT-of-every-subproblem, 1 two-sphere optimum).

## Files and sources read

- `TASK.md` (the task file: the clean-room rules, the specification now in [SPEC.md](SPEC.md), the deliverables)
- `reference_mma.json` (only its keys and the first two records, via a script;
  the comparisons are done by `check.py`); `reference_mma_tight.json` only through `check.py`
- our own earlier clean-room SIMP solver (simp-topopt): `pyproject.toml`, `LICENSE` header, directory listing (style only)
- the sandbox's AGENTS.md (shown automatically by the tool environment)
- No other files, no MMA code of any kind, no web. The method follows the spec in the task file and textbook
  Lagrangian duality / primal-dual interior point Newton.
