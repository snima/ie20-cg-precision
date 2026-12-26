# IE-20 Lean 4 Blueprint

Author: Nima Sahraneshinsamani
Monograph: *Ghostbusters of the Krylov Cliff: Closing the Precision Phase Transition of Conjugate Gradients (IE-20)*
DOI: [10.5281/zenodo.25657909](https://doi.org/10.5281/zenodo.25657909)

## Scope & Epistemic Honesty

This Mathlib-only Lean 4 package formally machine-checks the **core algebraic and spectral engines** underlying the monograph's new theorems (with zero `sorry` and only the three standard Lean axioms `[propext, Classical.choice, Quot.sound]`). It does **not** formalize the full 57-page monograph (e.g., floating-point rounding models, Szegő asymptotics, or convex-optimization duality); those remain paper-proved in the Zenodo monograph and verified numerically via independent multiprecision scripts.

## 1-to-1 Theorem Map

| Monograph Result (DOI `10.5281/zenodo.25657909`) | Lean Statement (`Challenge.lean`) | Lean Proof (`Solution.lean` / `Proof/`) | Status |
|---|---|---|---|
| **Theorem $\Sigma_{\mathrm{bin}}$ (Passband Defect, exact rational $4$-th power)** | `IE20.BinomialSieveDefectPow4Stmt` | `IE20.binomial_sieve_defect_pow4` (`Proof/BinomialSieve.lean`) | `[PROVED]` |
| **Theorem $\Sigma_{\mathrm{bin}}$ (Passband Defect, real exponent $2^{r/4}(1-x/2)^r$)** | `IE20.BinomialSieveDefectRpowStmt` | `IE20.binomial_sieve_defect_rpow` (`Proof/BinomialSieve.lean`) | `[PROVED]` |
| **Theorem $\Sigma_{\mathrm{bin}}$ ($\ell^1$ Coefficient Bound $\sum \binom{r}{j} 2^j \le 3^r$)** | `IE20.BinomialSieveL1BoundStmt` | `IE20.binomial_sieve_l1_bound` (`Proof/BinomialSieve.lean`) | `[PROVED]` |
| **Theorem $\Delta_{\mathrm{edge}}$ (Ground-State Doob Dirichlet Identity)** | `IE20.DoobDirichletIdentityStmt` | `IE20.doob_dirichlet_identity` (`Proof/DoobDirichlet.lean`) | `[PROVED]` |
| **Theorem $\Delta_{\mathrm{edge}}$ (Sturm–Liouville / Doob Telescoping Identity)** | `IE20.DoobSturmLiouvilleTelescopeStmt` | `IE20.doob_sturm_liouville_telescope` (`Proof/DoobDirichlet.lean`) | `[PROVED]` |
| **Construction `X-Æ-Split` (Exact Discrete Second-Derivative Identity)** | `IE20.XAESplitSecondDerivativeStmt` | `IE20.xae_split_second_derivative` (`Proof/XAESplit.lean`) | `[PROVED]` |

## Trusted Boundary

- `Challenge.lean` imports **only** `Mathlib`.
- `Solution.lean` exports exact proofs matching the `Prop` definitions in `Challenge.lean` verbatim and runs `#print axioms` on all six exported theorems.
- Verified with `scripts/check_boundary.py` and `scripts/negative_control.sh`.
