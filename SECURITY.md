# Security policy

## Reporting a vulnerability

Please report it **privately**, not in a public issue.

Go to the **Security** tab of this repository, choose **Report a vulnerability**, and fill in the form. Only you and the maintainer can see the report.

Can't use the form (for example in a private repository)? Write to hello@ludalunizz.com instead, with "Security" in the subject.

Please include:

- what happens and why you think it is a security problem,
- the steps to reproduce it,
- the numericalmma version (the commit or release) and your system.

You will get an acknowledgement as soon as I see the report. For a verified problem I aim to have a fix released within about 90 days, and I will tell you if it will take longer. If you want to be credited in the release notes, say so.

## Supported versions

Only the latest release (or the latest `main`, while there is no release) gets security fixes.

## What is in scope

numericalmma reads a case name from the command line (or the arrays you pass to `MMA.update` in Python) and prints results. It writes no files, and uses no network, credentials or other programs. `check.py` and the tests read only `reference_mma.json` and `reference_mma_tight.json` from the repository. A crash caused by those inputs is in scope, and so is a problem in how it uses numpy or scipy.

## What is not a vulnerability by itself

- Memory and time grow with n times m (the subproblem keeps m rows of length n); choose sizes you can afford.
- `MMA.update` trusts the arrays you give it: wrong lengths, `xmin >= xmax` or `d_i <= 0` give errors or meaningless numbers, not a security problem.
- Security problems in numpy or scipy themselves belong to those projects.

## Disclosure

Please give me the time above before you publish details. When a fix is released I will publish a GitHub security advisory that names the affected versions.
