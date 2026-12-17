import pathlib
import sys

import numpy as np
import pytest

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT))
import check  # noqa: E402
from numericalmma import MMA, subproblem  # noqa: E402
from numericalmma.cases import CASES, run  # noqa: E402


@pytest.fixture(scope="module")
def results():
    return check.evaluate()


@pytest.mark.parametrize("name", list(CASES))
def test_acceptance(results, name):
    mx, last = results[0][name]["reference_mma.json"]
    assert mx <= (1e-2 if name == "min_max_50" else 1e-4)
    assert last <= 1e-5


@pytest.mark.parametrize("name", list(CASES))
def test_subproblem_kkt(name):
    """Re-run every call and check the primal KKT conditions of each solved subproblem."""
    cs = CASES[name]()
    x = np.array(cs["x0"], float)
    n, m = len(x), cs["m"]
    xmin, xmax = np.full(n, float(cs["xmin"])), np.full(n, float(cs["xmax"]))
    opt = MMA(n, m, cs["move"], **cs.get("asy", {}))
    a, c, d = np.full(m, float(cs["a"])), np.full(m, float(cs["c"])), np.ones(m)
    for call in range(cs["N"]):
        if call == cs.get("reset_after"):
            opt.reset()
        fv, dfdx = cs["f"](x)
        opt.update(x, xmin, xmax, cs["f0"](x)[1], fv, dfdx, 1.0, a, c, d)
        assert subproblem.kkt_residual(*opt.last_solution, *opt.last_sub) < 1e-10


def test_two_spheres_optimum():
    x = np.array(run("two_spheres")[-1]["x"])
    assert np.allclose(x, [2.0175, 1.7800, 1.2375], atol=1e-3)
