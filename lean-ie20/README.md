# IE-20 · Lean companion

Nima Sahraneshinsamani

[Paper](../ghostbusters-of-the-krylov-cliff.pdf) · [Statement map](BLUEPRINT.md) · [Statements](Challenge.lean) · [Exports](Solution.lean)

This Mathlib companion covers six supporting statements. The complete classification in Theorem 1.1, the floating-point replay and the spectral subspace estimate in Proposition 4.2 are outside its scope.

The names in the Lean files are stable identifiers shared with the [earlier deposit](https://doi.org/10.5281/zenodo.25657909). The statement map gives their current mathematical context.

## Local checks

Use the pinned Lean toolchain. From this directory run

    lake build
    python3 scripts/check_boundary.py
    bash scripts/negative_control.sh

The proof sources are unchanged. See the exact statements and axiom checks before citing any formal result.
