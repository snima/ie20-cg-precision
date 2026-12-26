#!/usr/bin/env python3
"""Generate two authentic SIAM SIMAX / Numerische Mathematik journal figures for IE-20:
1. Scale Ladder (n = 10 -> 10^6) + Universal Collapse (P_CG / (c n)) in SIMAX style
2. Native (log10 K, -log10 eps) Phase & Bit-Budget Map at fixed n = 1,000 in SIMAX style

Author: Nima Sahraneshinsamani
"""
from __future__ import annotations

from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap

OUT_DIR = Path("/home/nima/Downloads/work_on_open_problems_v1/IE-20-cg-precision/release-ie20-final/pr_hero_candidates")
ART_DIR = Path("/home/nima/.gemini/antigravity/brain/ed60a134-a1d7-43c5-ad4b-d5e96361a560")
OUT_DIR.mkdir(parents=True, exist_ok=True)


def base_L(n: np.ndarray, nu: float = 1.0, eps_exp: float = 6.0) -> np.ndarray:
    K = (n / nu) ** 2
    eps = 10.0 ** (-eps_exp)
    return np.log2(n * K / eps)


def cliff_bits(n: np.ndarray, sigma: np.ndarray, nu: float = 1.0, c: float = 0.55) -> np.ndarray:
    return c * n * np.minimum(1.0, np.sqrt(np.maximum(sigma, 0.0) / (1.0 + nu)))


def save_both(fig: plt.Figure, name: str) -> None:
    p1 = OUT_DIR / name
    p2 = ART_DIR / name
    fig.savefig(p1, dpi=220, bbox_inches="tight", facecolor=fig.get_facecolor())
    fig.savefig(p2, dpi=220, bbox_inches="tight", facecolor=fig.get_facecolor())
    plt.close(fig)
    print(f"Saved {p1}")


# ---------------------------------------------------------------------------
# SIMAX 1: Scale Ladder (n = 10 -> 10^6) + Universal Collapse (P_CG / (c n))
# ---------------------------------------------------------------------------
def make_simax_unbounded_collapse() -> None:
    plt.rcParams.update({
        "font.family": "DejaVu Serif",
        "mathtext.fontset": "cm",
        "axes.linewidth": 0.85,
    })
    fig = plt.figure(figsize=(14.2, 5.9), facecolor="#FFFFFF")

    # (a) Scale Ladder n = 10 .. 10^6
    ax1 = fig.add_axes([0.07, 0.16, 0.40, 0.69], facecolor="#FFFFFF")
    n = np.geomspace(10, 1e6, 400)
    p_plain = base_L(n)
    p_sh = base_L(n) + cliff_bits(n, np.full_like(n, 0.05))
    p_sat = base_L(n) + cliff_bits(n, np.full_like(n, 2.0))
    p_bench = np.log2(n**5) + 0.35 * n * np.log2(np.log2(n + 2.0))

    # Subtle IEEE reference hairlines (placed cleanly to avoid curve crossings!)
    for bits, lbl, va_, mult in [
        (53, r"$\mathrm{binary64}\;(53)$", "top", 0.84),
        (113, r"$\mathrm{binary128}\;(113)$", "bottom", 1.16),
        (1024, r"$1024\;\mathrm{bits}$", "bottom", 1.16),
    ]:
        ax1.axhline(bits, color="#9CA3AF", ls="-.", lw=0.85, zorder=1)
        ax1.text(9.5e5, bits * mult, lbl, color="#4B5563", fontsize=7.8, ha="right", va=va_, style="italic")

    ax1.loglog(n, p_plain, color="#111827", lw=2.1, ls="-", label=r"$\sigma \leq 0:\;\Theta(L)$")
    ax1.loglog(n, p_sh, color="#1D4ED8", lw=1.9, ls="--", label=r"$\sigma = 0.05:\;\Theta(L + n\sqrt{\sigma_+})$")
    ax1.loglog(n, p_sat, color="#B91C1C", lw=2.2, ls="-", label=r"$\sigma \geq 1+\nu:\;\Theta(n)$")
    ax1.loglog(n, p_bench, color="#4B5563", lw=1.7, ls=":", label=r"$K=n^2,\varepsilon=n^{-2}:\;\Theta(n\log\log n)$")

    # Slope-1 triangle on the red Theta(n) curve
    x0, x1 = 4e3, 4e4
    y0 = float(p_sat[np.argmin(np.abs(n - x0))]) * 0.45
    y1 = y0 * (x1 / x0)
    ax1.plot([x0, x1, x1, x0], [y0, y0, y1, y0], color="#B91C1C", lw=0.9)
    ax1.text(x1 * 1.12, np.sqrt(y0 * y1), r"$\propto n$", color="#B91C1C", fontsize=9.0, va="center")

    # Unbounded arrow
    ax1.annotate(r"unbounded ($\to \infty$)",
                 xy=(6.5e5, 3.6e5), xytext=(1.6e4, 6.2e5),
                 arrowprops=dict(arrowstyle="->", color="#B91C1C", lw=1.1),
                 fontsize=8.6, color="#B91C1C", ha="center", style="italic")

    ax1.scatter([1e6], [float(p_plain[-1])], s=30, color="#111827", zorder=6)
    ax1.annotate(rf"$\approx {int(round(p_plain[-1]))}$ bits at $n=10^6$",
                 xy=(9.2e5, float(p_plain[-1])), xytext=(6.5e4, 18),
                 arrowprops=dict(arrowstyle="->", color="#111827", lw=1.0),
                 fontsize=8.3, color="#111827", ha="center")

    ax1.set_xlim(10, 1.3e6)
    ax1.set_ylim(12, 3e6)
    ax1.set_xlabel(r"Dimension $n$  ($K = n^2$, $\varepsilon = 10^{-6}$)", fontsize=10.5)
    ax1.set_ylabel(r"Bit precision $P_{\mathrm{CG}}(n, K, \varepsilon)$", fontsize=10.5)
    ax1.set_title(r"(a) Unbounded growth vs. logarithmic floor", fontsize=11.0, loc="left", pad=8)
    ax1.grid(True, which="major", ls=":", color="#D1D5DB")
    ax1.legend(loc="upper left", fontsize=8.0, frameon=True, facecolor="white", edgecolor="#9CA3AF")

    # (b) Universal Rescaled Collapse P_CG / (c n)
    ax2 = fig.add_axes([0.55, 0.16, 0.40, 0.69], facecolor="#FFFFFF")
    sig = np.linspace(-0.8, 3.0, 400)
    y_nu0 = np.minimum(1.0, np.sqrt(np.maximum(sig, 0.0) / 1.0))
    y_nu1 = np.minimum(1.0, np.sqrt(np.maximum(sig, 0.0) / 2.0))
    y_nu3 = np.minimum(1.0, np.sqrt(np.maximum(sig, 0.0) / 4.0))

    ax2.axvspan(-0.8, 0.0, color="#F3F4F6", alpha=0.85, zorder=0)
    ax2.axvspan(2.0, 3.0, color="#FEF2F2", alpha=0.65, zorder=0)

    ax2.plot(sig, y_nu0, color="#B91C1C", lw=1.7, ls="--", label=r"$\nu \to 0$ ($K \gg n^2$): kink at $\sigma = 1$")
    ax2.plot(sig, y_nu1, color="#111827", lw=2.3, ls="-", label=r"$\nu = 1$ ($K = n^2$): kink at $\sigma = 2$")
    ax2.plot(sig, y_nu3, color="#1D4ED8", lw=1.7, ls="-.", label=r"$\nu = 3$ ($K = n^2/9$): kink at $\sigma = 4$")

    ax2.scatter([1.0, 2.0], [1.0, 1.0], s=36, color="#B91C1C", zorder=6)
    ax2.axvline(0.0, color="#B91C1C", lw=1.5)
    ax2.axvline(2.0, color="#9CA3AF", lw=0.9, ls=":")
    ax2.axhline(1.0, color="#6B7280", lw=0.9, ls=":")

    ax2.text(-0.40, 0.55, r"$\sigma \leq 0$" + "\n" + r"$\lim P_{\mathrm{CG}}/n = 0$", ha="center", va="center",
             fontsize=9.0, color="#374151")
    ax2.text(2.50, 0.55, r"$\sigma \geq 1+\nu$" + "\n" + r"$P_{\mathrm{CG}} = \Theta(n)$", ha="center", va="center",
             fontsize=9.0, color="#7F1D1D")
    ax2.annotate(r"saturation $\sigma = 1+\nu$", xy=(2.0, 1.0), xytext=(2.18, 0.90),
                 arrowprops=dict(arrowstyle="->", color="#B91C1C", lw=1.0),
                 fontsize=8.3, color="#B91C1C", style="italic")

    ax2.set_xlim(-0.8, 3.0)
    ax2.set_ylim(-0.04, 1.16)
    ax2.set_xlabel(r"Log-slack $\sigma = \ln(E_{n+1}(K)/\varepsilon)$", fontsize=10.5)
    ax2.set_ylabel(r"Rescaled limit $\lim_{n\to\infty} P_{\mathrm{CG}} / (c\,n)$", fontsize=10.5)
    ax2.set_title(r"(b) Universal collapse and exact saturation", fontsize=11.0, loc="left", pad=8)
    ax2.grid(True, ls=":", color="#D1D5DB")
    ax2.legend(loc="lower right", fontsize=8.0, frameon=True, facecolor="white", edgecolor="#9CA3AF")

    fig.suptitle(r"Figure 1. Unbounded bit-precision growth and universal collapse of $P_{\mathrm{CG}}(n,K,\varepsilon)$ (IE-20)",
                 fontsize=12.0, color="#111827", y=0.955)
    fig.text(0.5, 0.025, r"N. Sahraneshinsamani (2026)  —  DOI: 10.5281/zenodo.25657909  —  Lean 4 core engines: snima/ie20-cg-precision",
             ha="center", fontsize=8.5, color="#4B5563", style="italic")
    save_both(fig, "pr_hero_simax_unbounded_collapse.png")


# ---------------------------------------------------------------------------
# SIMAX 2: Native (log10 K, -log10 eps) Practitioner Lookup Map at n = 1,000
# ---------------------------------------------------------------------------
def make_simax_Keps_lookup() -> None:
    plt.rcParams.update({
        "font.family": "DejaVu Serif",
        "mathtext.fontset": "cm",
        "axes.linewidth": 0.85,
    })
    fig = plt.figure(figsize=(13.6, 5.9), facecolor="#FFFFFF")

    n0 = 1000.0
    # Grid in log10(K) in [2, 12] and -log10(eps) in [1, 16]
    logK = np.linspace(2.0, 12.0, 320)
    neg_logEps = np.linspace(1.0, 16.0, 280)
    LK, NLE = np.meshgrid(logK, neg_logEps)
    K = 10.0 ** LK
    eps = 10.0 ** (-NLE)

    # Exact-arithmetic Chebyshev/horizon order: E_{n+1}(K) ~ 2 * exp(-2*n/sqrt(K)) * (1 / (n^(3/2) + ...))
    # Standard horizon m_*(K, eps) = min(sqrt(K) ln(2 + 1/(eps K^(3/4))), eps^(-2/3))
    # Exact log-horizon ln(1 / E_{n+1}(K)) ~ 2*n/sqrt(K) + 1.5*ln(min(n, sqrt(K)))
    nu = n0 / np.sqrt(K)
    ln_inv_E = 2.0 * nu + 1.5 * np.log(np.minimum(n0, np.sqrt(K)))
    ln_inv_eps = NLE * np.log(10.0)
    sigma = ln_inv_eps - ln_inv_E  # sigma > 0 <=> eps < E_{n+1}(K)

    L = np.log2(n0 * K / eps)
    # Continuous bit-order formula across the whole (K, eps) plane at n = 1,000
    B = L + 0.55 * n0 * np.minimum(1.0, np.sqrt(np.maximum(sigma, 0.0) / (1.0 + nu)))

    ax = fig.add_axes([0.09, 0.16, 0.78, 0.69], facecolor="#FFFFFF")
    cmap = LinearSegmentedColormap.from_list(
        "simax_keps",
        ["#F8FAFC", "#E2E8F0", "#CBD5E1", "#FDE68A", "#FB923C", "#DC2626", "#7F1D1D"],
    )
    cf = ax.contourf(LK, NLE, np.log2(B), levels=28, cmap=cmap, alpha=0.92)

    # Exact horizon curve sigma = 0 in (log10 K, -log10 eps)
    horizon_nle = ln_inv_E[0, :] / np.log(10.0)
    ax.plot(logK, horizon_nle, color="#B91C1C", lw=2.3, label=r"Exact horizon $\varepsilon = E_{n+1}(K)$  ($\sigma = 0$)")

    # Contours at 64, 113, 256, 512 bits
    cs = ax.contour(LK, NLE, B, levels=[64, 113, 256, 512], colors="#111827", linewidths=[1.3, 1.6, 1.3, 1.6])
    fmt = {64: "64b", 113: "113b (FP128)", 256: "256b", 512: "512b"}
    ax.clabel(cs, inline=True, fontsize=8.4, fmt=lambda v: fmt.get(int(round(v)), f"{int(v)}b"),
              colors="#111827", manual=[(5.6, 14.2), (6.1, 11.2), (6.9, 9.2), (8.2, 8.8)])

    # Vertical benchmark line K = n^2 (log10 K = 6 for n = 1,000)
    ax.axvline(6.0, color="#1D4ED8", ls="--", lw=1.2, alpha=0.8)
    ax.text(6.08, 1.45, r"$K = n^2 = 10^6$  ($\nu = 1$)", color="#1D4ED8", fontsize=8.8, style="italic")

    ax.text(3.8, 7.0, r"$\sigma \leq 0$  (Below horizon)" + "\n" + r"$P_{\mathrm{CG}} = \Theta(\log_2(nK/\varepsilon))$" + "\n" + r"($\approx 30\text{–}90$ bits)",
            ha="center", va="center", fontsize=9.5, color="#111827",
            bbox=dict(boxstyle="square,pad=0.4", fc="white", ec="#6B7280", lw=0.9))
    ax.text(9.6, 13.5, r"$\sigma > 0$  (Above horizon)" + "\n" + r"$P_{\mathrm{CG}} = \Theta(n)$ bits ($\approx 500+$ bits at $n=10^3$)",
            ha="center", va="center", fontsize=9.5, color="#7F1D1D",
            bbox=dict(boxstyle="square,pad=0.4", fc="white", ec="#B91C1C", lw=0.9))

    ax.set_xlim(2.0, 12.0)
    ax.set_ylim(1.0, 16.0)
    ax.set_xlabel(r"Condition number $\log_{10} K$", fontsize=10.8)
    ax.set_ylabel(r"Target backward accuracy $-\log_{10} \varepsilon$", fontsize=10.8)
    ax.set_title(r"Figure 2. Direct $(K, \varepsilon)$ bit-precision lookup map at $n = 1{,}000$", fontsize=11.5, loc="left", pad=10)
    ax.grid(True, ls=":", color="#D1D5DB")
    ax.legend(loc="lower right", fontsize=8.6, frameon=True, facecolor="white", edgecolor="#9CA3AF")

    cax = fig.add_axes([0.89, 0.16, 0.018, 0.69])
    cb = fig.colorbar(cf, cax=cax)
    cb.set_ticks([np.log2(t) for t in [32, 64, 113, 256, 512]])
    cb.set_ticklabels(["32", "64", "113", "256", "512"])
    cb.set_label("Required bits (at n = 1,000)", fontsize=9.5)

    fig.text(0.5, 0.025,
             r"N. Sahraneshinsamani (2026)  —  IE-20 Full-Space Classification (DOI: 10.5281/zenodo.25657909)  —  snima/ie20-cg-precision",
             ha="center", fontsize=8.5, color="#4B5563", style="italic")
    save_both(fig, "pr_hero_simax_Keps_lookup.png")


if __name__ == "__main__":
    make_simax_unbounded_collapse()
    make_simax_Keps_lookup()
    print("BOTH SIMAX FIGURES GENERATED.")
