# Ghostbusters of the Krylov Cliff

**The precision transition of conjugate gradients**

Nima Sahraneshinsamani · 26 December 2026

[Read the paper](ghostbusters-of-the-krylov-cliff.pdf) · [LaTeX](ghostbusters-of-the-krylov-cliff.tex) · [Finite checks](verification/README.md) · [Lean companion](lean-ie20/README.md)

How many significand bits suffice for classical conjugate gradients to reach a prescribed true backward error by step $n$? This paper proposes a constant-factor classification for [IE-20](https://github.com/ajt60gaibb/OpenProblemsInNLA/blob/main/linear-systems-and-elimination/IE-20/README.md). Independent review of the full classification is pending.

## Scope of the result

The input is stored exactly at the tested precision. Each scalar operation admits an arbitrary bounded relative error. Products and additions are separate. Success is measured with the true residual over steps $0,\ldots,n$.

For $n\ge 2$ let $L=\log_2(nK/\varepsilon)$, $\nu=n/\sqrt K$, and $\sigma=\ln(E_{n+1}(K)/\varepsilon)$. The index $n+1$ includes the final tested iterate. Put $\sigma_+=\max(\sigma,0)$, using zero if the exact horizon value vanishes.

In the transition band $m_*/15<n<3m_*$ or when $|\sigma|\le1$, the proposed order is

$$
P_{\rm CG}\asymp L+n\min\left\{1,\sqrt{\frac{\sigma_+}{1+\nu}}\right\}.
$$

**Scope correction.** The short expression in the [earlier summary table](https://github.com/snima/ie20-cg-precision/blob/ef658eb5d40831def75ba4db8dcb1fb94f05c170/ghostbusters-of-the-krylov-cliff.tex#L154) cannot apply to all parameters. At $K=n^3$ and $\varepsilon=n^{-2}$ it gives at most order $n$, while the established outer result gives order $n\log n$. Theorem 1.1 states the global expression with the extra term. Section 10 gives the calculation. The scalar case is separate.

## The Krylov Field Guide

| Field name | Paper location | Topic |
| --- | --- | --- |
| Gecko | Proposition 3.1 | Balance at contact |
| Nautilus | Proposition 4.1 | Geometric growth along the chain |
| Moth | Section 5 | Two localized modes |
| Beaver | Section 8 | Terminal length control |
| Bat | Section 9 | Filtered resolvent row |

Proposition 4.2 and Remark 4.3 treat the leading spectral subspace and a uniform-path comparison. Lemma 6.1 gives an exact identity with explicit defects.

## Reading and citation

The first eleven sections contain the main paper. The appendices preserve auxiliary bounds and numerical observations. The six [Lean statements](lean-ie20/Challenge.lean) cover selected identities only. The full classification has no end-to-end formal verification.

- [Current manuscript](ghostbusters-of-the-krylov-cliff.pdf) and [source](ghostbusters-of-the-krylov-cliff.tex). Compile the source with pdfLaTeX until references stabilize, keeping the plates and figures directories beside it.
- [Earlier Zenodo deposit](https://doi.org/10.5281/zenodo.25657909). This link identifies the earlier deposit. Cite the specific file or record consulted.
- [Outer bounds](https://github.com/snima/ie20-cg-precision/tree/a4be887f5d60b900344d646b6b7996ab4efcb197) used in Section 1.

The older plotting programs and numerical experiments are retained for readers of earlier work. The figures embedded in the current paper are the ones referenced by its LaTeX source.
