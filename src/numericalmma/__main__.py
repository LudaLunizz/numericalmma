"""CLI: python -m numericalmma <case|all>  -> JSON on stdout, same shape as reference_mma.json."""
import json
import sys

from .cases import CASES, run


def main():
    if len(sys.argv) != 2 or (sys.argv[1] != "all" and sys.argv[1] not in CASES):
        sys.exit("usage: python -m numericalmma <" + "|".join(CASES) + "|all>")
    names = list(CASES) if sys.argv[1] == "all" else [sys.argv[1]]
    json.dump({name: run(name) for name in names}, sys.stdout)
    print()


if __name__ == "__main__":
    main()
