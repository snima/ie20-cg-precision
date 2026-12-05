# IE-20 Extended Partial Resolution Package

**Author:** Nima Sahraneshinsamani

This directory contains the complete, self-contained manuscript (`ie20-cg-precision.tex` / `ie20-cg-precision.pdf`), reproducible 2D/3D figure generator (`generate_figures.py` $\to$ `figures/`), and pure-stdlib zero-float verification suite (`run_all.py`) classifying the worst-case bit-precision complexity $P_{\mathrm{CG}}(n, K, \varepsilon)$ of IE-20 up to universal multiplicative constants across **both** half-spaces separated by
$$m_*(K, \varepsilon) := \min\!\left\{\sqrt{K}\ln\!\left(2 + \frac{1}{\varepsilon K^{3/4}}\right),\; \varepsilon^{-2/3}\right\}:$$
- **$n \ge 3\,m_*(K, \varepsilon)$:** $P_{\mathrm{CG}}(n, K, \varepsilon) = \Theta(\log_2(nK/\varepsilon))$ (**Theorem F++**, proved from elementary linear algebra with zero external backward-error black boxes);
- **$2 \le n \le \frac{1}{15}\,m_*(K,\varepsilon)$ ($K>2$, $\varepsilon<2M(K)$):** Theorem B+ and Theorems H.1+–H.2+ give matching bounds. For $K\ge6n^2$ and $1000\le n\le0.104\,\varepsilon^{-2/3}$, the fixed-$T$ extension gives $\Omega(\log_2(nK/\varepsilon)+n)$. The upper bound matches on subregimes with bounded $U_{\mathrm{term}}$.
- **Benchmark slice ($K = n^2, \varepsilon = n^{-2}$, $n \ge 2$):** $P_{\mathrm{CG}}(n, n^2, n^{-2}) = \Theta(n\log_2\log_2(n+2))$ (**Corollary 1.2**);
- **Boundary regimes ($n = 1$, $1 \le K \le 2$, or $n \ge 2, \varepsilon \ge M(K)$):** closed via Holden's Theorems 2.1 and Corollaries 8.1–8.2;
- **Sole surviving open region (`Partially resolved`):** the narrow $45\times$ phase-transition cliff $\frac{1}{15}\,m_*(K, \varepsilon) < n < 3\,m_*(K, \varepsilon)$, analyzed in Section 5 of `ie20-cg-precision.pdf`.

## Figures (`figures/` + Native TikZ)
1. `fig1_3d_phase_space.pdf` — 3D horizon sandwich ($\frac{1}{15}m_* < n < 3m_*$) and $n = 10^4$ 2D phase slice.
2. `fig2_3d_precision_surface.pdf` — 3D theoretical bit-precision terrain at $n = 10^4$.
3. *(Native TikZ in `ie20-cg-precision.tex`, Sec. 2)* — The Two-World Bridge architecture of Theorem F++.
4. `fig4_polynomials.pdf` — Parity-free reciprocal $\pi(s)$ and filtered Chebyshev $p_*(\lambda)$ polynomials.
5. *(Native TikZ in `ie20-cg-precision.tex`, Sec. 3)* — The Dual-Throttle Bootstrap of Theorem B+ (`Lemma L13` $\ell_{1/3}$ + `Lemma B.4+` spectral counting).
6. `fig5_two_outlier_hijack.pdf` — Computed 100-digit two-outlier finite-termination hijack ($s = 40, T = 6, \mu = 0$) and spectral anatomy.
7. `fig6_frontier_diagnostics.pdf` — Track 2A `float64` ghost refutation ($-1.7854$) and Track 2B 120-digit $\delta \to 0$ scaling.

## Reproducing Results
1. Run the 8-suite pure-stdlib exact rational (`fractions.Fraction`) and numerical verification script:
   ```bash
   python3 run_all.py
   ```
2. Regenerate all 2D/3D vector PDF plots into `figures/` (`matplotlib` + `numpy`):
   ```bash
   python3 generate_figures.py
   ```
3. Compile the self-contained 26-page manuscript:
   ```bash
   pdflatex -interaction=nonstopmode ie20-cg-precision.tex && pdflatex -interaction=nonstopmode ie20-cg-precision.tex
   ```
