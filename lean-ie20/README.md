# IE-20 Core Algebraic & Spectral Engines (Lean 4)

**Author:** Nima Sahraneshinsamani  
**Monograph:** *Ghostbusters of the Krylov Cliff: Closing the Precision Phase Transition of Conjugate Gradients (IE-20)* — [Zenodo DOI: 10.5281/zenodo.25657909](https://doi.org/10.5281/zenodo.25657909)

## Overview

This standalone, Mathlib-only Lean 4 package (`leanprover/lean4:v4.35.0`, Mathlib `v4.35.0`) machine-checks six core algebraic and spectral theorems used in the monograph:

1. **`IE20.binomial_sieve_defect_pow4`** — Exact fourth-power passband defect bound `(1 - F_r(x))^4 ≤ (81 / 128)^r` for `x ∈ [1/2, 1]` (Theorem $\Sigma_{\mathrm{bin}}$).
2. **`IE20.binomial_sieve_defect_rpow`** — Real-exponent passband defect bound `1 - F_r(x) ≤ 2^(r/4) (1 - x/2)^r` for `x ∈ [1/2, 1]` (Theorem $\Sigma_{\mathrm{bin}}$).
3. **`IE20.binomial_sieve_l1_bound`** — $\ell^1$ coefficient bound `∑_{j=⌈r/4⌉}^r C(r, j) 2^j ≤ 3^r` (Theorem $\Sigma_{\mathrm{bin}}$).
4. **`IE20.doob_dirichlet_identity`** — Exact ground-state Doob Dirichlet form identity for symmetric tridiagonal operators (Theorem $\Delta_{\mathrm{edge}}$).
5. **`IE20.doob_sturm_liouville_telescope`** — Exact Sturm–Liouville / Doob edge-flux telescoping identity between top and excited eigenfunctions (Theorem $\Delta_{\mathrm{edge}}$).
6. **`IE20.xae_split_second_derivative`** — Exact discrete second-derivative identity for the `X-Æ-Split` construction.

See [`BLUEPRINT.md`](BLUEPRINT.md) for the exact 1-to-1 mapping to the monograph and scope boundaries.

## Verification

```bash
export PATH="$HOME/.elan/bin:$PATH"
lake build
python3 scripts/check_boundary.py
bash scripts/negative_control.sh
```

All six exported theorems compile with zero `sorry` and depend only on the standard Lean axioms `[propext, Classical.choice, Quot.sound]`.
