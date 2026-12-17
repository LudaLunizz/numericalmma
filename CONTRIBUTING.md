# Contributing

Issues and pull requests are welcome. This file is the setup and the exact
commands; the [README](README.md) says what numericalmma does.

## Setup

| Path | What it is |
|---|---|
| `src/numericalmma/mma.py` | the `MMA` class: asymptotes, bounds, approximation, `update()` and `reset()` |
| `src/numericalmma/subproblem.py` | the dual subproblem solver and a KKT residual check |
| `src/numericalmma/cases.py` | the seven reference cases and their runner |
| `src/numericalmma/__main__.py` | the command line |
| `tests/test_referee.py` | the reference cases, KKT of every subproblem, the two-sphere optimum |
| `check.py`, `reference_mma*.json` | compare the seven cases with `mma.rs` results |
| `docs/SPEC.md`, `docs/CLEAN-ROOM.md` | the step as specified, and the clean-room record |

You need Python 3.10 or newer: `pip install -r requirements.txt pytest`.

numericalmma is clean-room code (see the README). Please only contribute code you
wrote yourself from the method, not code copied or translated from other
MMA, GCMMA or CCSA programs.

## Before you open a pull request

These are what CI runs (`.github/workflows/`):

```sh
pip install -r requirements.txt pytest
python -m pytest -q
python check.py
```

## Conventions

- **GitHub Actions are pinned to a full commit SHA** with the version in a
  comment; Dependabot proposes updates.

## Issues and pull requests

Open an issue first for anything beyond a typo, saying what you want and why.
Work on a branch named `<issue number>-short-name`, and start the pull request
description with `Closes #<number>`. Wait for CI to be green; the maintainer
merges with a rebase (linear history).
