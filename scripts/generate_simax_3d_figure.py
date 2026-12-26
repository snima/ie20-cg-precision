#!/usr/bin/env python3
"""Generate Figure 3 (3D Bit-Precision Surface Piercing the 53-Bit IEEE binary64 Plane)
in the exact SIAM SIMAX / Numerische Mathematik editorial style matching Figures 1 & 2.

Author: Nima Sahraneshinsamani
"""
from __future__ import annotations

from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, LightSource
from mpl_toolkits.mplot3d import Axes3D  # noqa: F401

OUT_DIR = Path("/home/nima/Downloads/work_on_open_problems_v1/IE-20-cg-precision/release-ie20-final/pr_hero_candidates")
ART_DIR = Path("/home/nima/.gemini/antigravity/brain/ed60a134-a1d7-43c5-ad4b-d5e96361a560")
OUT_DIR.mkdir(parents=True, exist_ok=True)


def total_bits(n: np.ndarray, sigma: np.ndarray, nu: float = 1.0, eps_exp: float = 6.0, c: float = 0.55) -> np.ndarray:
    K = (n / nu) ** 2
    eps = 10.0 ** (-eps_exp)
    L = np.log2(n * K / eps)
    return L + c * n * np.minimum(1.0, np.sqrt(np.maximum(sigma, 0.0) / (1.0 + nu)))


def main() -> None:
    plt.rcParams.update({
        "font.family": "DejaVu Serif",
        "mathtext.fontset": "cm",
        "axes.linewidth": 0.85,
    })

    fig = plt.figure(figsize=(14.2, 6.1), facecolor="#FFFFFF")

    # (a) 3D Bit Surface Piercing the 53-bit FP64 Plane (extended to n = 1,024 -> >500 bits!)
    ax1 = fig.add_axes([0.02, 0.09, 0.54, 0.78], projection="3d", facecolor="#FFFFFF")
    sig = np.linspace(-0.7, 1.3, 58)
    n_g = np.linspace(32, 1024, 48)
    S, N = np.meshgrid(sig, n_g)
    B = total_bits(N, S)

    cmap_simax = LinearSegmentedColormap.from_list(
        "simax3d",
        ["#F1F5F9", "#CBD5E1", "#FDE68A", "#FB923C", "#DC2626", "#7F1D1D"],
    )
    ls = LightSource(azdeg=225, altdeg=42)
    rgb = ls.shade(B, cmap=cmap_simax, vert_exag=0.008, blend_mode="soft")

    # Horizontal 53-bit IEEE binary64 slicing plane
    ax1.plot_surface(S, N, np.full_like(B, 53.0), color="#1D4ED8", alpha=0.14, linewidth=0)
    ax1.plot([-0.7, 1.3, 1.3, -0.7, -0.7], [32, 32, 1024, 1024, 32], [53, 53, 53, 53, 53],
             color="#1D4ED8", lw=1.0, ls="--", alpha=0.8)

    # Main 3D Bit Surface
    ax1.plot_surface(S, N, B, facecolors=rgb, rstride=2, cstride=2,
                     edgecolor="#1F2937", linewidth=0.22, alpha=0.96, antialiased=True)

    # Exact cliff ridge sigma = 0
    b_cliff = total_bits(n_g, np.zeros_like(n_g))
    ax1.plot(np.zeros_like(n_g), n_g, b_cliff + 3.0, color="#B91C1C", lw=2.3, zorder=10)

    ax1.view_init(elev=25, azim=-128)
    ax1.set_xlim(-0.7, 1.3)
    ax1.set_ylim(32, 1024)
    ax1.set_zlim(0, 560)
    ax1.set_zticks([53, 113, 256, 512])
    ax1.set_zticklabels(["53\n(FP64)", "113", "256", "512"], fontsize=8.4)
    ax1.set_yticks([64, 256, 512, 768, 1024])
    ax1.set_xlabel(r"$\sigma = \ln(E_{n+1}(K)/\varepsilon)$", fontsize=10.2, labelpad=8)
    ax1.set_ylabel(r"Dimension $n$", fontsize=10.2, labelpad=9)
    ax1.set_zlabel(r"Bits $P_{\mathrm{CG}}$", fontsize=10.2, labelpad=8)
    for axis in (ax1.xaxis, ax1.yaxis, ax1.zaxis):
        axis.pane.fill = True
        axis.pane.set_facecolor("#F8FAFC")
        axis.pane.set_edgecolor("#CBD5E1")
        axis._axinfo["grid"]["color"] = "#E2E8F0"
    ax1.set_title(r"(a) 3D precision surface vs. 53-bit $\mathrm{binary64}$ plane", fontsize=11.0, color="#111827", pad=4)

    # (b) Concrete cross-sections up to n = 2,048 (piercing 1,024 bits!)
    ax2 = fig.add_axes([0.60, 0.16, 0.36, 0.68], facecolor="#FFFFFF")
    sig_1d = np.linspace(-0.7, 1.8, 320)
    for n0, col, ls_ in [
        (128, "#4B5563", ":"),
        (512, "#1D4ED8", "--"),
        (1024, "#D97706", "-."),
        (2048, "#B91C1C", "-"),
    ]:
        ax2.plot(sig_1d, total_bits(np.full_like(sig_1d, n0), sig_1d), color=col, lw=1.9, ls=ls_, label=rf"$n = {n0:,}$")

    ax2.axhline(53, color="#1D4ED8", lw=0.95, ls="--", alpha=0.8)
    ax2.text(-0.66, 75, r"$\mathrm{binary64}\;(53)$", color="#1D4ED8", fontsize=8.2, style="italic")
    ax2.axhline(1024, color="#9CA3AF", lw=0.9, ls="-.")
    ax2.text(1.75, 1042, r"$1{,}024\;\mathrm{bits}$", color="#4B5563", fontsize=8.2, ha="right", style="italic")
    ax2.axvline(0.0, color="#B91C1C", lw=1.4)

    ax2.set_xlim(-0.7, 1.8)
    ax2.set_ylim(0, 1240)
    ax2.set_xlabel(r"Log-slack $\sigma = \ln(E_{n+1}(K)/\varepsilon)$", fontsize=10.5)
    ax2.set_ylabel(r"Required bits $P_{\mathrm{CG}}$", fontsize=10.5)
    ax2.set_title(r"(b) Cross-sections up to $n = 2{,}048$ ($K = n^2$)", fontsize=11.0, loc="left", pad=8)
    ax2.grid(True, ls=":", color="#D1D5DB")
    ax2.legend(loc="upper left", fontsize=8.4, frameon=True, facecolor="white", edgecolor="#9CA3AF")

    fig.suptitle(r"Figure 3. 3D bit-precision surface piercing $\mathrm{binary64}$ (53 bits) and cross-sections past $1{,}024$ bits",
                 fontsize=12.0, color="#111827", y=0.955)
    fig.text(0.5, 0.025, r"N. Sahraneshinsamani (2026)  —  DOI: 10.5281/zenodo.25657909  —  snima/ie20-cg-precision",
             ha="center", fontsize=8.5, color="#4B5563", style="italic")

    p1 = OUT_DIR / "ie20_simax_3d_surface.png"
    p2 = ART_DIR / "ie20_simax_3d_surface.png"
    fig.savefig(p1, dpi=220, bbox_inches="tight", facecolor=fig.get_facecolor())
    fig.savefig(p2, dpi=220, bbox_inches="tight", facecolor=fig.get_facecolor())
    plt.close(fig)
    print(f"Saved {p1}")


if __name__ == "__main__":
    main()
