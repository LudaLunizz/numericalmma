# Changelog

## 0.1.2 (2026-12-25)

- The README now opens with a demo GIF of the solver. No change in the code.

## 0.1.1 (2026-12-22)

- README copyright line; no change in the code.

## 0.1.0 (2026-12-17)

- First release: clean-room MMA referee. One update step of the Method of Moving Asymptotes
  (Svanberg's form with artificial variables y, z), with the convex subproblem solved through its dual
  by a primal-dual interior point Newton method to a residual of 1e-14.
- Seven reference cases (`check.py`) matching `mma.rs` of the Generative Design Engine plugin; every
  remaining gap shrinks by about 10^4 when `mma.rs` solves its own subproblem tighter.
- Tests: the seven cases, a KKT check of every solved subproblem, the two-sphere optimum (15 tests, ~1 s).
