# IE-20 · Finite checks

Nima Sahraneshinsamani

Use Python 3 with assertions enabled. SymPy is needed for path.py and stages.py. Run from this directory.

    python3 -B verify.py
    python3 -B replay.py
    python3 -B path.py
    python3 -B stages.py
    python3 -B exact.py

| File | Test | Limit |
| --- | --- | --- |
| verify.py | Six rational enclosures from certificates.json, with invalid primal and dual controls | Section 11, finite instances |
| replay.py | Eight small diagonal replays, including the final true residual | Arithmetic legality on these examples |
| path.py | Four path spectra, Gram matrices, endpoint terms and negative controls | Uniform path in Remark 4.3 |
| stages.py | Shifted Gram identity, sign controls, corners, truncation and block sums | Finite checks of intermediate statements |
| exact.py | Flow identity, rescaling inequalities and binomial coefficients | Exact checks on selected inputs |

These tests do not establish the uniform bounds or the full classification.
