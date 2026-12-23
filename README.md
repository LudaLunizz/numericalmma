# numericalmma

Clean-room Python reference implementation of one update step of the Method of Moving Asymptotes
(MMA, Svanberg 1987, in the form with artificial variables of his 2007 note). MIT licensed: free for
anyone to use, also commercially.

<img src="docs/demo.gif" width="860" alt="numericalmma sizing the five segments of a cantilever, with the moving asymptotes closing in">

It is a *referee*: a second, independent implementation used to check the numbers of another MMA,
the `mma.rs` module of the
[Generative Design Engine plugin for SolidCraft](https://github.com/LudaLunizz/Generative-design-plugin-for-SolidCraft).
It shares no code with that module and none with any published MMA, GCMMA or CCSA code. Its siblings
for topology optimisation are [numericaltop](https://github.com/LudaLunizz/numericaltop),
[numericaltopo2d](https://github.com/LudaLunizz/numericaltopo2d) and
[numericaltopo3d](https://github.com/LudaLunizz/numericaltopo3d).

The problem, n design variables x and m constraints:

```text
minimise   f0(x) + a0 z + sum_i (c_i y_i + d_i y_i^2 / 2)
subject to f_i(x) - a_i z - y_i <= 0,   xmin <= x <= xmax,   y >= 0,   z >= 0
```

With a_i = 0 and large c_i this is `min f0 s.t. f_i <= 0`; with f0 = 0, a0 = 1, a_i = 1 it minimises
`max_i f_i`.

Each call moves the asymptotes, builds the convex separable approximation around the current design
and solves it exactly through its dual: for fixed multipliers every design variable and every y_i
has a closed-form minimiser, z becomes the dual constraint `a . lambda <= a0`, and the concave dual is
solved by a primal-dual interior point Newton method to a residual of 1e-14. The exact step is written
out in [docs/SPEC.md](docs/SPEC.md).

## Install

```bash
python3 -m venv .venv
.venv/bin/pip install .
```

NumPy and SciPy are the only dependencies.

## Usage

Command line (runs one of the seven reference cases, or all of them, and prints JSON with one record
`{k, change, f0, f, x}` per call):

```bash
numericalmma cantilever_5
numericalmma all
```

As a library:

```python
import numpy as np
from numericalmma.mma import MMA

opt = MMA(n=3, m=1, move=0.5)          # s_init=0.5, s_incr=1.2, s_decr=0.7 by default
x = np.array([0.5, 0.5, 0.5])
xmin, xmax = np.zeros(3), np.ones(3)    # arrays of length n
for _ in range(30):
    df0 = np.ones(3)                     # minimise sum(x)
    fval = np.array([1.0 - x @ x])       # subject to |x|^2 >= 1
    dfdx = (-2 * x)[None]
    change = opt.update(x, xmin, xmax, df0, fval, dfdx, a0=1.0, a=[0.0], c=[1000.0], d=[1.0])
print(x)  # about (0.577, 0.577, 0.577)
```

`update` replaces `x` in place and returns the largest change of a variable; `reset()` forgets the
asymptote history (use it when the problem changes, for example a continuation step).

## Reference cases

`reference_mma.json` holds the outcomes of `mma.rs` (Generative Design Engine plugin, main `182074e`)
on seven fixed cases, run as a black box through its public interface; `reference_mma_tight.json` is
the same code with its own subproblem solved about 10^4 times tighter. `python check.py` runs all
seven and prints dev = max_j |x_mine - x_ref| / (xmax - xmin), the largest over the run and at the
last call:

| case | n, m | vs `mma.rs` max / last | vs `mma.rs` tight max / last |
|---|---|---|---|
| two_spheres | 3, 2 | 9.3e-9 / 7.8e-9 | 9.3e-13 / 7.8e-13 |
| min_max_1d | 1, 2 | 2.0e-10 / 6.7e-19 | 2.0e-14 / 6.7e-19 |
| cantilever_5 (Svanberg's five-beam cantilever) | 5, 1 | 3.1e-7 / 5.6e-8 | 3.1e-11 / 4.9e-12 |
| cantilever_5_asy (other asymptote settings) | 5, 1 | 3.3e-7 / 5.9e-8 | 3.3e-11 / 6.0e-12 |
| compliance_like_500 (with a reset halfway) | 500, 1 | 1.2e-5 / 1.3e-8 | 1.1e-9 / 1.3e-12 |
| min_max_50 | 50, 3 | 2.5e-3 / 1.1e-7 | 8.1e-7 / 9.7e-11 |
| infeasible_5 | 5, 1 | 2.9e-9 / 9.6e-10 | 2.9e-13 / 9.6e-14 |

Every gap shrinks by about 10^4 against the tight file, so what is left against `reference_mma.json` is
`mma.rs`'s own subproblem tolerance, not a difference in the step. The band `check.py` allows is 1e-4
of the range per call (1e-2 for `min_max_50`) and 1e-5 at the last call. A full run takes under a
second.

## Tests

```bash
pip install pytest
python -m pytest -q
```

The seven cases against the reference, the KKT conditions of every solved subproblem, and the
two-sphere optimum (about (2.0175, 1.7800, 1.2375)) without any reference: 15 tests, about 1 s.

Known limit: `d_i` must be positive (the closed form for y divides by it); every case here uses d = 1.

## Clean room

The code was written by an AI coding agent in a separate sandbox. It worked from a written description
of the step ([docs/SPEC.md](docs/SPEC.md)), the mathematics of Svanberg's papers, and textbook
Lagrangian duality and interior point methods. It did not open `mma.rs`, any other file of the plugin,
or any published MMA / GCMMA / CCSA code or port (Svanberg's MATLAB `mmasub` / `subsolv`, NLopt, Python
or C++ ports), and it did no web searches. Its full tool-call transcript was checked afterwards for
reads of those sources; there were none.

The written description was prepared by someone who had read `mma.rs`, so both implement the same
step on purpose. That is what makes the numbers comparable. It also means numericalmma catches coding
mistakes in an MMA, not a wrong choice of method. See [docs/CLEAN-ROOM.md](docs/CLEAN-ROOM.md) for the
agent's own record.

## Licence

Copyright © 2026 LudaLunizz.

MIT, see [LICENSE](LICENSE).

Contact: hello@ludalunizz.com.
