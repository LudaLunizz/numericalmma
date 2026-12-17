"""Run all cases, compare with both reference files, print PASS/FAIL (exit 0 only on PASS)."""
import json
import pathlib
import sys

import numpy as np

HERE = pathlib.Path(__file__).parent
sys.path.insert(0, str(HERE / "src"))
from numericalmma.cases import CASES, run  # noqa: E402


def devs(name, mine, ref):
    cs = CASES[name]()
    span = float(cs["xmax"]) - float(cs["xmin"])
    return [float(np.max(np.abs(np.array(a["x"]) - np.array(b["x"])))) / span for a, b in zip(mine, ref)]


def evaluate():
    """Return {case: {file: (max dev, last dev)}} and the overall pass flag."""
    refs = {f: json.loads((HERE / f).read_text()) for f in ("reference_mma.json", "reference_mma_tight.json")}
    out, ok = {}, True
    for name in CASES:
        mine = run(name)
        out[name] = {}
        for f, ref in refs.items():
            assert len(mine) == len(ref[name]), name
            dv = devs(name, mine, ref[name])
            out[name][f] = (max(dv), dv[-1])
        mx, last = out[name]["reference_mma.json"]
        ok &= mx <= (1e-2 if name == "min_max_50" else 1e-4) and last <= 1e-5
    return out, ok


if __name__ == "__main__":
    out, ok = evaluate()
    print(f"{'case':22s} {'ref max':>10s} {'ref last':>10s} {'tight max':>10s} {'tight last':>10s}")
    for name, r in out.items():
        a, b = r["reference_mma.json"], r["reference_mma_tight.json"]
        print(f"{name:22s} {a[0]:10.2e} {a[1]:10.2e} {b[0]:10.2e} {b[1]:10.2e}")
    print("PASS" if ok else "FAIL")
    sys.exit(0 if ok else 1)
