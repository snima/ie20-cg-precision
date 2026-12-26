# Closing the Precision Phase Transition of Conjugate Gradients (IE-20)

**Author:** Nima Sahraneshinsamani  
**Full Monograph (57 pages, PDF):** [https://doi.org/10.5281/zenodo.25657909](https://doi.org/10.5281/zenodo.25657909)  
**Companion Lean 4 Verification (Core Engines):** `lean-ie20/` (Mathlib `v4.35.0`, zero `sorry`, standard axioms only)

---

## Executive Summary

Open Problem **IE-20** asks for the worst-case IEEE floating-point bit-precision $P_{\mathrm{CG}}(n, K, \varepsilon)$ required for $n$-step Hestenes–Stiefel Conjugate Gradients on $n \times n$ SPD systems ($\kappa_2(A) \le K$) to attain backward error $\eta(x_j) \le \varepsilon$ for some $0 \le j \le n$.

Our 57-page monograph (*Ghostbusters of the Krylov Cliff*, [DOI: 10.5281/zenodo.25657909](https://doi.org/10.5281/zenodo.25657909)) characterizes $P_{\mathrm{CG}}(n, K, \varepsilon)$ across the full $(n, K, \varepsilon)$ phase diagram around the exact-arithmetic worst-case curve $E_n(K)$ (with log-slack $s := \ln(E_n(K)/\varepsilon)$ and $L := \log_2(n K / \varepsilon)$):

1. **Pre-boundary shoulder ($s > 0$, $K \asymp n^2$):**
   - **Matching lower bound (via explicit witness `W2*`, Theorem $\Delta_{\mathrm{edge}}$, and Rounding Lemma R):**
     $$P_{\mathrm{CG}}(n, K, \varepsilon) \ge c\, n \sqrt{(s - C/n)_+} - C \ln n,$$
     eliminating the previous $0.9/\sqrt{n}$ dead zone down to $O(1)$ steps of the critical cliff $s = 0$.
   - **Upper bound (via $B^*$-decoupling and exact chain convexity):**
     $$P_{\mathrm{CG}}(n, K, \varepsilon) \le C\bigl(L + n\sqrt{s_+ \ln n} + n^{2/3}\bigr).$$
2. **Post-boundary regime ($s < 0$) and the Krylov Cliff:**
   - **Sharp phase transition:** Below the cliff ($s \le -c/L$), $P_{\mathrm{CG}}(n, K, \varepsilon) = \Theta(L)$ (logarithmic precision suffices); above the cliff, precision jumps linearly in $n\sqrt{s}$.
   - **Localized ghost immunity (Theorem $\Sigma_{\mathrm{bin}}$):** Using the Binomial-Sieve passband polynomial, localized spectral perturbations above $\sigma = (cp)^2/K$ are filtered exponentially in filter degree $r$ with $\ell^1$ coefficient budget $\le 3^r$.
3. **Explicit large-$K$ linear lower bound ($K \ge 2n^2$):**
   - Finite-dimension exact rational certificate proving $P_{\mathrm{CG}}(n, K, \varepsilon) > \lfloor (n-1)/512 \rfloor$ for all $n \ge 2^{19}+1$ (and matching scaling across all $n \ge 2$ via the logarithmic floor).
4. **Honest remaining open questions:**
   - Removing the $\sqrt{\ln n}$ factor from the upper shoulder (Target 2 / Constant Lemma P `(L0)`),
   - Upgrading transfer loss from $p^{-1}$ / $p^{-3/2}$ to one-step resolution $O(1/n)$ to close the thin $O(1/L)$ post-boundary strip and $n^{2/3}$ floor (Target 1 / `D60`),
   - The $O(1/n)$ sub-step critical strip $|s| \lesssim C/n$.

---

## Machine-Checked Lean 4 Companion (`lean-ie20/`)

To provide an independently auditable formal anchor for the key algebraic and spectral identities introduced in the monograph, `lean-ie20/` formalizes six core theorems in Lean 4 (`v4.35.0`, Mathlib only, zero `sorry`, axioms restricted strictly to `[propext, Classical.choice, Quot.sound]`):

- `IE20.binomial_sieve_defect_pow4` & `IE20.binomial_sieve_defect_rpow` — Passband defect bounds for Theorem $\Sigma_{\mathrm{bin}}$.
- `IE20.binomial_sieve_l1_bound` — $\ell^1$ coefficient bound $\sum_{j=\lceil r/4 \rceil}^r \binom{r}{j} 2^j \le 3^r$.
- `IE20.doob_dirichlet_identity` & `IE20.doob_sturm_liouville_telescope` — Ground-state Doob Dirichlet form and Sturm–Liouville telescoping identities for Theorem $\Delta_{\mathrm{edge}}$.
- `IE20.xae_split_second_derivative` — Exact discrete second-derivative identity for Construction `X-Æ-Split`.

All proofs pass `lake build`, `python3 scripts/check_boundary.py`, and `bash scripts/negative_control.sh`.

---

## Citation

```bibtex
@article{Sahraneshinsamani2026GhostbustersIE20,
  author  = {Nima Sahraneshinsamani},
  title   = {Ghostbusters of the Krylov Cliff: Closing the Precision Phase Transition of Conjugate Gradients (IE-20)},
  year    = {2026},
  month   = dec,
  publisher = {Zenodo},
  doi     = {10.5281/zenodo.25657909},
  url     = {https://doi.org/10.5281/zenodo.25657909}
}
```
