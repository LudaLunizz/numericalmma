"""The seven test cases of docs/SPEC.md and a runner that records each call."""
import numpy as np

from .mma import MMA


def _two_spheres():
    s = np.array([[5.0, 2, 1], [3, 4, 3]])
    f0 = lambda x: (x @ x, 2 * x)
    f = lambda x: (((x - s) ** 2).sum(1) - 9, 2 * (x - s))
    return dict(x0=[4.0, 3, 2], xmin=0, xmax=5, move=1.0, a=0, c=1000, N=30, m=2, f0=f0, f=f)


def _min_max_1d():
    f0 = lambda x: (0.0, np.zeros(1))
    f = lambda x: (np.array([(x[0] - 1) ** 2, (x[0] + 1) ** 2]), np.array([[2 * (x[0] - 1)], [2 * (x[0] + 1)]]))
    return dict(x0=[0.8], xmin=-2, xmax=2, move=0.5, a=1, c=1000, N=30, m=2, f0=f0, f=f)


def _cantilever(**asy):
    w = np.array([61.0, 37, 19, 7, 1])
    f0 = lambda x: (0.0624 * x.sum(), np.full(5, 0.0624))
    f = lambda x: (np.array([(w / x**3).sum() - 1]), (-3 * w / x**4)[None])
    return dict(x0=[5.0] * 5, xmin=1, xmax=10, move=1.0, a=0, c=1000, N=20, m=1, f0=f0, f=f, asy=asy)


def _compliance_like_500():
    n = 500
    w = 1 + np.sin(np.arange(1, n + 1)) ** 2
    f0 = lambda x: ((w / x).sum() / n, -w / x**2 / n)
    f = lambda x: (np.array([x.sum() / (0.4 * n) - 1]), np.full((1, n), 1 / (0.4 * n)))
    return dict(x0=[0.5] * n, xmin=0.001, xmax=1, move=0.2, a=0, c=1000, N=25, m=1, f0=f0, f=f, reset_after=12)


def _min_max_50():
    n, m = 50, 3
    T = 0.5 + 0.4 * np.sin(1.7 * np.outer(np.arange(1, m + 1), np.arange(1, n + 1)))
    f0 = lambda x: (0.0, np.zeros(n))
    f = lambda x: (((x - T) ** 2).sum(1) / n, 2 * (x - T) / n)
    return dict(x0=[0.5] * n, xmin=0, xmax=1, move=0.5, a=1, c=1000, N=30, m=m, f0=f0, f=f)


def _infeasible_5():
    f0 = lambda x: (x.sum(), np.ones(5))
    f = lambda x: (np.array([10 - x.sum()]), -np.ones((1, 5)))
    return dict(x0=[0.5] * 5, xmin=0, xmax=1, move=0.5, a=0, c=100, N=15, m=1, f0=f0, f=f)


CASES = {
    "two_spheres": _two_spheres,
    "min_max_1d": _min_max_1d,
    "cantilever_5": _cantilever,
    "cantilever_5_asy": lambda: _cantilever(s_init=0.2, s_incr=1.3, s_decr=0.65),
    "compliance_like_500": _compliance_like_500,
    "min_max_50": _min_max_50,
    "infeasible_5": _infeasible_5,
}


def run(name, keep_infos=False):
    """Run one case; return the list of records {k, change, f0, f, x}."""
    cs = CASES[name]()
    x = np.array(cs["x0"], float)
    n, m = len(x), cs["m"]
    xmin, xmax = np.full(n, float(cs["xmin"])), np.full(n, float(cs["xmax"]))
    opt = MMA(n, m, cs["move"], **cs.get("asy", {}))
    a, c, d = np.full(m, float(cs["a"])), np.full(m, float(cs["c"])), np.ones(m)
    records, infos = [], []
    for call in range(cs["N"]):
        if call == cs.get("reset_after"):
            opt.reset()
        _, df0 = cs["f0"](x)
        fv, dfdx = cs["f"](x)
        change = opt.update(x, xmin, xmax, df0, fv, dfdx, 1.0, a, c, d)
        infos.append(opt.last_info)
        f0v, _ = cs["f0"](x)
        fv, _ = cs["f"](x)
        records.append({"k": opt.k, "change": change, "f0": float(f0v), "f": [float(v) for v in fv], "x": x.tolist()})
    return (records, infos) if keep_infos else records
