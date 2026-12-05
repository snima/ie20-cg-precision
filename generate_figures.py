#!/usr/bin/env python3
"""Generate publication-quality 2D and 3D vector PDF figures for the IE-20 manuscript."""

from __future__ import annotations

import os
from decimal import Decimal, getcontext
import math
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import colors
from matplotlib.patches import Patch
from matplotlib.lines import Line2D
from mpl_toolkits.mplot3d import Axes3D  # noqa: F401

OUT_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "figures")
os.makedirs(OUT_DIR, exist_ok=True)

# Clean publication typography & colorblind-safe palette
plt.rcParams.update({
    "font.family": "serif",
    "mathtext.fontset": "cm",
    "font.size": 10,
    "axes.titlesize": 11,
    "axes.labelsize": 10.2,
    "xtick.labelsize": 9.0,
    "ytick.labelsize": 9.0,
    "legend.fontsize": 8.4,
    "axes.linewidth": 0.85,
    "grid.linewidth": 0.5,
    "grid.alpha": 0.35,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
})

NAVY = "#1B365D"
TEAL = "#00798C"
TERRA = "#C84B31"
AMBER = "#D9822B"
GOLD = "#C59B08"
SLATE = "#4A5568"


def m_star(K: np.ndarray, eps: np.ndarray) -> np.ndarray:
    b1 = np.sqrt(K) * np.log(2.0 + 1.0 / (eps * (K ** 0.75)))
    b2 = eps ** (-2.0 / 3.0)
    return np.minimum(b1, b2)


def M_holden(K: np.ndarray) -> np.ndarray:
    return (K - 1.0) / np.sqrt(8.0 * K * (K + 1.0))


def U_term_val(n: float, K: np.ndarray, eps: np.ndarray) -> np.ndarray:
    t1 = 1.0 / ((n ** 1.5) * eps)
    t2 = (K / (n ** 2)) * (np.log(3.0 + np.sqrt(n) / (eps * K)) ** 2)
    return np.minimum(t1, t2)


def fig1_3d_phase_space() -> None:
    fig = plt.figure(figsize=(12.8, 5.25))
    gs = fig.add_gridspec(1, 2, width_ratios=[1.15, 1.0], wspace=0.22)

    # --- Panel (a): 3D roof (3 m_*) and floor (m_*/15) ---
    ax3d = fig.add_subplot(gs[0, 0], projection="3d")
    lk = np.linspace(1.0, 10.0, 75)
    le = np.linspace(0.9, 9.0, 75)
    LK, LE = np.meshgrid(lk, le)
    K_grid = 10.0 ** LK
    eps_grid = 10.0 ** (-LE)
    MS = m_star(K_grid, eps_grid)

    Z_roof = np.clip(np.log10(3.0 * MS), 0.3, 6.8)
    Z_floor = np.clip(np.log10(MS / 15.0), 0.3, 6.8)

    ax3d.plot_surface(
        LK, LE, Z_roof,
        color=TEAL, alpha=0.56, edgecolor=NAVY, linewidth=0.16, antialiased=True,
    )
    ax3d.plot_surface(
        LK, LE, Z_floor,
        color=TERRA, alpha=0.68, edgecolor="#7C2514", linewidth=0.16, antialiased=True,
    )

    # Crease ridge where Branch 1 == Branch 2 (3 m_* height)
    crease_le, crease_lk, crease_z = [], [], []
    for k_val in np.logspace(1.0, 10.0, 120):
        lo, hi = 0.2, 9.5
        for _ in range(45):
            mid = 0.5 * (lo + hi)
            ep = 10.0 ** (-mid)
            diff = np.sqrt(k_val) * np.log(2.0 + 1.0 / (ep * (k_val ** 0.75))) - (ep ** (-2.0 / 3.0))
            if diff > 0:
                lo = mid
            else:
                hi = mid
        ep_c = 10.0 ** (-0.5 * (lo + hi))
        zc = np.log10(3.0 * (ep_c ** (-2.0 / 3.0)))
        if 0.8 <= 0.5 * (lo + hi) <= 9.0 and zc <= 6.8:
            crease_lk.append(np.log10(k_val))
            crease_le.append(0.5 * (lo + hi))
            crease_z.append(zc + 0.05)
    ax3d.plot(crease_lk, crease_le, crease_z, color=NAVY, lw=2.2)

    # 1D Holden benchmark curve (K=n^2, eps=n^-2, n) -> lk=2*ln, le=2*ln, z=ln
    ln_bench = np.linspace(0.6, 4.4, 80)
    ax3d.plot(2.0 * ln_bench, 2.0 * ln_bench, ln_bench, color=GOLD, lw=2.6, zorder=10)
    ax3d.scatter([6.0], [6.0], [3.0], color=GOLD, edgecolor="black", s=45, zorder=11)

    ax3d.set_xlabel(r"$\log_{10} K$", labelpad=7)
    ax3d.set_ylabel(r"$\log_{10}(1/\varepsilon)$", labelpad=7)
    ax3d.set_zlabel(r"$\log_{10} n$", labelpad=5)
    ax3d.set_xlim(1.0, 10.0)
    ax3d.set_ylim(0.9, 9.0)
    ax3d.set_zlim(0.3, 8.2)
    ax3d.view_init(elev=22, azim=-108)
    ax3d.set_title(r"(a) 3D Horizon Sandwich ($\frac{1}{15}m_* < n < 3m_*$)", pad=6)

    handles_3d = [
        Patch(facecolor=TEAL, alpha=0.65, edgecolor=NAVY, label=r"Roof $n = 3\,m_*(K,\varepsilon)$ (above: Thm. F++)"),
        Patch(facecolor=TERRA, alpha=0.72, edgecolor="#7C2514", label=r"Floor $n = \frac{1}{15}\,m_*(K,\varepsilon)$ (below: Thm. B+/H)"),
        Line2D([0], [0], color=NAVY, lw=2.1, label=r"Branch 1 / 2 crease ($\sqrt{K}\ln\approx\varepsilon^{-2/3}$)"),
        Line2D([0], [0], color=GOLD, lw=2.5, marker="o", markersize=5, markeredgecolor="black",
               label=r"Holden benchmark $(K{=}n^2,\,\varepsilon{=}n^{-2})$"),
    ]
    ax3d.legend(handles=handles_3d, loc="upper left", bbox_to_anchor=(0.01, 0.99),
                frameon=True, framealpha=0.93, fontsize=7.6)

    # --- Panel (b): 2D Phase Slice at fixed n = 10^4 ---
    ax2d = fig.add_subplot(gs[0, 1])
    n_fix = 1e4
    lk2 = np.linspace(0.0, 12.2, 460)
    le2 = np.linspace(0.0, 10.3, 400)
    LK2, LE2 = np.meshgrid(lk2, le2)
    K2 = 10.0 ** LK2
    eps2 = 10.0 ** (-LE2)
    MS2 = m_star(K2, eps2)
    M_K2 = M_holden(K2)

    b1_term = (K2 / (n_fix ** 2)) * (np.log(3.0 + np.sqrt(n_fix) / (eps2 * K2)) ** 2)
    b2_term = 1.0 / ((n_fix ** 1.5) * eps2)

    Z_cat = np.zeros_like(LK2)
    non_bnd = (K2 > 2.0) & (eps2 < M_K2)
    Z_cat[non_bnd & (n_fix >= 3.0 * MS2)] = 1
    Z_cat[non_bnd & (n_fix < 3.0 * MS2) & (n_fix > MS2 / 15.0)] = 2
    small_n = non_bnd & (n_fix <= MS2 / 15.0)
    Z_cat[small_n & (b1_term <= b2_term)] = 3
    Z_cat[small_n & (b1_term > b2_term)] = 4

    cmap = colors.ListedColormap(["#E5E7EB", "#CBE7EC", "#F6D594", "#F2C6B8", "#E39B89"])
    norm = colors.BoundaryNorm([-0.5, 0.5, 1.5, 2.5, 3.5, 4.5], cmap.N)
    ax2d.pcolormesh(LK2, LE2, Z_cat, cmap=cmap, norm=norm, shading="auto", rasterized=True)

    ax2d.contourf(
        LK2, LE2, np.where(Z_cat == 2, 1.0, 0.0),
        levels=[0.5, 1.5], colors="none", hatches=["////"],
    )

    ax2d.contour(LK2, LE2, np.where(non_bnd, n_fix / (3.0 * MS2), np.nan), levels=[1.0], colors=[TEAL], linewidths=2.0)
    ax2d.contour(LK2, LE2, np.where(non_bnd, n_fix / (MS2 / 15.0), np.nan), levels=[1.0], colors=[TERRA], linewidths=2.0)
    with np.errstate(divide="ignore", invalid="ignore"):
        bnd_ratio = np.where(K2 > 1.01, eps2 / M_K2, np.nan)
    ax2d.contour(LK2, LE2, bnd_ratio, levels=[1.0], colors=[SLATE], linewidths=1.3, linestyles="-.")

    # Extended K >= 6 n^2 region down to n <= 0.1 eps^{-2/3}
    k_ext_thresh = np.log10(6.0 * (n_fix ** 2))
    le_ext = 1.5 * np.log10(10.0 * n_fix)
    ax2d.plot([k_ext_thresh, 12.2], [le_ext, le_ext], color="#7C2514", ls="--", lw=1.6)
    ax2d.plot([k_ext_thresh, k_ext_thresh], [le_ext, 10.3], color="#7C2514", ls="--", lw=1.3)

    # Benchmark star (K=n^2, eps=n^-2) => (8, 8)
    ax2d.scatter([8.0], [8.0], marker="*", s=200, color=GOLD, edgecolor="black", linewidth=0.9, zorder=10)
    ax2d.annotate(
        r"$(n^2, n^{-2})$: $\Theta(n\log\log n)$",
        xy=(8.0, 8.0), xytext=(1.9, 8.85),
        fontsize=8.2, fontweight="bold", color="#222222",
        bbox=dict(boxstyle="round,pad=0.22", fc="white", ec=GOLD, alpha=0.95),
        arrowprops=dict(arrowstyle="->", color="black", lw=1.0),
    )

    # Clean, non-overlapping direct labels
    ax2d.text(3.8, 1.55, r"Boundary ($\varepsilon \geq M(K)$ or $K\leq 2$)" + "\n" + r"$\Theta(\log(nK/\varepsilon))$",
              fontsize=8.0, color=SLATE, ha="center")
    ax2d.text(3.4, 4.9, "Large-$n$ Plain\n" + r"$n \geq 3\,m_*(K,\varepsilon)$" + "\n" + r"$\Theta(\log(nK/\varepsilon))$",
              fontsize=8.8, color=NAVY, ha="center", fontweight="bold")
    ax2d.text(7.2, 6.25, r"$45\times$ Open Cliff",
              fontsize=8.2, color="#7A4B00", ha="center", fontweight="bold",
              bbox=dict(boxstyle="round,pad=0.20", fc="white", ec=AMBER, alpha=0.94))
    ax2d.text(10.65, 9.15, "Small-$n$\n" + r"$n \leq \frac{1}{15}m_*$",
              fontsize=8.3, color="#6B1D12", ha="center", fontweight="bold",
              bbox=dict(boxstyle="round,pad=0.18", fc="#FFF7F5", ec=TERRA, alpha=0.90))
    ax2d.annotate(
        r"$\Omega(n)$ lower bound" + "\n" + r"$K \geq 6n^2,\; n \leq 0.1\,\varepsilon^{-2/3}$",
        xy=(10.5, le_ext), xytext=(9.9, 6.75),
        fontsize=7.6, color="#7C2514", ha="center",
        bbox=dict(boxstyle="round,pad=0.16", fc="white", ec="#7C2514", alpha=0.92),
        arrowprops=dict(arrowstyle="->", color="#7C2514", lw=0.95),
    )

    ax2d.set_xlabel(r"$\log_{10} K$")
    ax2d.set_ylabel(r"$\log_{10}(1/\varepsilon)$")
    ax2d.set_xlim(0.0, 12.2)
    ax2d.set_ylim(0.0, 10.3)
    ax2d.set_title(r"(b) 2D Phase Map Slice at $n = 10^4$", pad=8)
    ax2d.grid(True, linestyle=":", alpha=0.4)

    fig.savefig(os.path.join(OUT_DIR, "fig1_3d_phase_space.pdf"), bbox_inches="tight", pad_inches=0.08)
    plt.close(fig)


def fig2_3d_precision_surface() -> None:
    fig = plt.figure(figsize=(9.4, 5.5))
    ax = fig.add_subplot(111, projection="3d")
    ax.set_position([0.12, 0.06, 0.80, 0.76])

    n_fix = 1e4
    N = 95
    lk = np.linspace(1.0, 12.0, N)
    le = np.linspace(1.0, 9.5, N)
    LK, LE = np.meshgrid(lk, le)
    K = 10.0 ** LK
    eps = 10.0 ** (-LE)
    MS = m_star(K, eps)
    UT = U_term_val(n_fix, K, eps)

    P_log = np.log2(n_fix * K / eps)
    P_small = P_log + n_fix * np.log2(2.0 + UT)
    ratio = np.clip((np.log10(3.0 * MS) - np.log10(n_fix)) / np.log10(45.0), 0.0, 1.0)
    smooth_s = ratio * ratio * (3.0 - 2.0 * ratio)
    Z_comb = np.where(
        n_fix >= 3.0 * MS, P_log,
        np.where(n_fix <= MS / 15.0, P_small, (1.0 - smooth_s) * P_log + smooth_s * P_small)
    )
    Z_plot = np.log10(Z_comb)

    # Evaluate cell-center classification with bright, distinct colors and light mesh
    LK_c = 0.5 * (LK[:-1, :-1] + LK[1:, 1:])
    LE_c = 0.5 * (LE[:-1, :-1] + LE[1:, 1:])
    Z_c = 0.25 * (Z_plot[:-1, :-1] + Z_plot[1:, :-1] + Z_plot[:-1, 1:] + Z_plot[1:, 1:])
    MS_c = m_star(10.0 ** LK_c, 10.0 ** (-LE_c))

    facecolors = np.empty(Z_c.shape + (4,), dtype=float)
    for i in range(Z_c.shape[0]):
        for j in range(Z_c.shape[1]):
            if n_fix >= 3.0 * MS_c[i, j]:
                t = np.clip((Z_c[i, j] - 1.4) / 1.5, 0.0, 1.0)
                facecolors[i, j] = (0.18 + 0.12 * t, 0.72 + 0.10 * t, 0.63 + 0.08 * t, 0.94)
            elif n_fix <= MS_c[i, j] / 15.0:
                t = np.clip((Z_c[i, j] - 3.5) / 2.2, 0.0, 1.0)
                facecolors[i, j] = (0.90 + 0.06 * t, 0.25 + 0.06 * (1 - t), 0.20, 0.96)
            else:
                t = np.clip((Z_c[i, j] - 2.0) / 3.0, 0.0, 1.0)
                facecolors[i, j] = (0.98, 0.78 - 0.10 * t, 0.22, 0.92)

    ax.plot_surface(
        LK, LE, Z_plot,
        facecolors=facecolors, rstride=1, cstride=1,
        edgecolor=(0.15, 0.15, 0.15, 0.16), linewidth=0.22, shade=False, antialiased=True,
    )

    ax.set_xlabel(r"$\log_{10} K$", labelpad=8)
    ax.set_ylabel(r"$\log_{10}(1/\varepsilon)$", labelpad=8)
    ax.zaxis.set_rotate_label(False)
    z_lbl = ax.set_zlabel(r"$\log_{10}\widetilde{P}_{\mathrm{CG}}$" + "\n(bits)", labelpad=14, rotation=0)
    ax.set_xlim(1.0, 12.0)
    ax.set_ylim(1.0, 9.5)
    ax.set_zlim(1.3, 6.2)
    ax.view_init(elev=24, azim=-122)
    title_obj = ax.set_title(r"Theoretical Bit-Precision Landscape at $n = 10^4$", pad=34)

    legend_items = [
        Patch(facecolor=(0.24, 0.77, 0.67, 0.94), edgecolor="#333333",
              label=r"Large-$n$ plain ($n \geq 3\,m_*$): $\Theta(\log(nK/\varepsilon))$ bits"),
        Patch(facecolor=(0.98, 0.75, 0.22, 0.92), edgecolor="#333333",
              label=r"Open $45\times$ horizon cliff ($\frac{1}{15}m_* < n < 3\,m_*$): bounded above by Thm. B+"),
        Patch(facecolor=(0.92, 0.27, 0.20, 0.96), edgecolor="#333333",
              label=r"Small-$n$ mountain ($n \leq \frac{1}{15}\,m_*$): $\Theta(n\log(2 + U_{\mathrm{term}}))$ bits"),
    ]
    leg = ax.legend(handles=legend_items, loc="upper center", bbox_to_anchor=(0.52, 1.11),
                    frameon=True, framealpha=0.95, fontsize=8.2)

    fig.savefig(
        os.path.join(OUT_DIR, "fig2_3d_precision_surface.pdf"),
        bbox_inches="tight", bbox_extra_artists=[z_lbl, title_obj, leg], pad_inches=0.14,
    )
    plt.close(fig)


def fig4_polynomials() -> None:
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.8, 4.35))

    x_grid = np.linspace(1e-4, 0.5 * np.pi, 1400)
    s_grid = np.sin(x_grid) ** 2
    for ell, col, ls in [(15, NAVY, "-"), (16, TERRA, "-.")]:
        G = (np.sin(ell * x_grid) ** 2) / (ell ** 2)
        pi_val = (s_grid - G) / (s_grid ** 2)
        ratio = np.abs(1.0 - s_grid * pi_val) / pi_val
        ax1.plot(s_grid, ratio, color=col, lw=1.7, ls=ls, label=rf"$\ell = {ell}$ ($\deg\pi = {ell - 2}$)")
        ax1.axhline(4.0 / (ell ** 2), color=col, lw=1.1, ls=":", alpha=0.9,
                    label=rf"Envelope $4/{ell}^2 \approx {4.0/(ell**2):.4f}$")

    ax1.set_xlim(0.0, 1.0)
    ax1.set_ylim(0.0, 0.0245)
    ax1.set_xlabel(r"$s = \lambda/\Lambda \in (0, 1]$")
    ax1.set_ylabel(r"$|1 - s\pi(s)| / \pi(s)$")
    ax1.set_title(r"(a) Branch 2: Parity-Free Reciprocal Control")
    ax1.grid(True, linestyle=":")
    ax1.legend(loc="upper right", fontsize=8.0, frameon=True, framealpha=0.94)

    K = 100.0
    m = 5
    j2 = 18
    lam = np.logspace(np.log10(1.0 / K), 0.0, 1200)

    x_dir = 1.0 - lam
    u_prev = np.ones_like(lam)
    u_curr = 2.0 * x_dir
    for _ in range(1, m):
        u_prev, u_curr = u_curr, 2.0 * x_dir * u_curr - u_prev
    q_j1 = (u_curr / (m + 1.0)) ** 2

    a_arg = (1.0 + 1.0 / K - 2.0 * lam) / (1.0 - 1.0 / K)
    a_zero = (1.0 + 1.0 / K) / (1.0 - 1.0 / K)
    t_prev = np.ones_like(lam)
    t_curr = a_arg.copy()
    z_prev, z_curr = 1.0, a_zero
    for _ in range(1, j2):
        t_prev, t_curr = t_curr, 2.0 * a_arg * t_curr - t_prev
        z_prev, z_curr = z_curr, 2.0 * a_zero * z_curr - z_prev
    c_j2 = t_curr / z_curr
    p_star = q_j1 * c_j2
    env = (8.0 * np.exp(-2.0 * j2 / np.sqrt(K))) / (K * lam)

    ax2.loglog(lam, np.maximum(np.abs(q_j1), 1e-10), color=AMBER, lw=1.4, ls="--",
               label=r"Dirichlet filter $q_{10}(\lambda) < 4/(K\lambda)$")
    ax2.loglog(lam, np.maximum(np.abs(p_star), 1e-10), color=TEAL, lw=1.5,
               label=r"$|p_*(\lambda)| = |q_{10}(\lambda) C_{18}(\lambda)|$")
    ax2.loglog(lam, env, color=NAVY, lw=1.5, ls=":",
               label=r"Bound $8 e^{-2 j_2 / \sqrt{K}} / (K\lambda)$")

    ax2.set_xlim(1.0 / K, 1.0)
    ax2.set_ylim(2e-5, 1.5)
    ax2.set_xlabel(r"Eigenvalue $\lambda \in [1/K, 1]$ ($K = 100$)")
    ax2.set_ylabel(r"Polynomial magnitude")
    ax2.set_title(r"(b) Branch 1: Filtered Chebyshev $p_*(\lambda)$ ($j_1=10,\,j_2=18$)")
    ax2.grid(True, which="both", linestyle=":")
    ax2.legend(loc="lower left", fontsize=8.0, frameon=True, framealpha=0.94)

    fig.tight_layout()
    fig.savefig(os.path.join(OUT_DIR, "fig4_polynomials.pdf"), bbox_inches="tight", pad_inches=0.06)
    plt.close(fig)


def dec_dot(u: list[Decimal], v: list[Decimal]) -> Decimal:
    return sum(ui * vi for ui, vi in zip(u, v))


def dec_mv_Ms_outlier(v: list[Decimal], s: int, T_vals: list[Decimal]) -> list[Decimal]:
    out = [Decimal(0)] * len(v)
    out[0] = v[0] - v[1]
    for i in range(1, s - 1):
        out[i] = -v[i - 1] + Decimal(2) * v[i] - v[i + 1]
    out[s - 1] = -v[s - 2] + Decimal(2) * v[s - 1]
    for idx, tv in enumerate(T_vals):
        out[s + idx] = tv * v[s + idx]
    return out


def fig5_two_outlier_hijack() -> None:
    getcontext().prec = 100
    s = 40
    n = s + 1
    T = Decimal(6)
    u = Decimal(2) ** (-14)
    sigma = u * u
    tau = (u * u) / Decimal(1024 * n)
    T_prime = T + tau

    bA = [Decimal(1)] + [Decimal(0)] * (s - 1) + [Decimal(1)]
    xA = [Decimal(0)] * (s + 1)
    rA = list(bA)
    pA = list(bA)
    rhoA = dec_dot(rA, rA)
    norm_bA = rhoA.sqrt()
    etaA = []
    for step in range(n + 1):
        res = dec_mv_Ms_outlier(xA, s, [T])
        res = [bi - ri for bi, ri in zip(bA, res)]
        rn = dec_dot(res, res).sqrt()
        xn = dec_dot(xA, xA).sqrt()
        etaA.append(float(rn / (T * xn + norm_bA)))
        if step == n or rhoA == 0:
            break
        wA = dec_mv_Ms_outlier(pA, s, [T])
        al = rhoA / dec_dot(pA, wA)
        xA = [xi + al * pi for xi, pi in zip(xA, pA)]
        rA = [ri - al * wi for ri, wi in zip(rA, wA)]
        rn_new = dec_dot(rA, rA)
        be = rn_new / rhoA
        pA = [ri + be * pi for ri, pi in zip(rA, pA)]
        rhoA = rn_new

    bH = [Decimal(1)] + [Decimal(0)] * (s - 1) + [Decimal(1), sigma]
    xH = [Decimal(0)] * (s + 2)
    rH = list(bH)
    pH = list(bH)
    rhoH = dec_dot(rH, rH)
    etaQ = []
    denom_Q = Decimal(1) + sigma
    for step in range(n + 1):
        x_proj = list(xH[:s]) + [(xH[s] + xH[s + 1]) / denom_Q]
        res = dec_mv_Ms_outlier(x_proj, s, [T])
        res = [bi - ri for bi, ri in zip(bA, res)]
        rn = dec_dot(res, res).sqrt()
        xn = dec_dot(x_proj, x_proj).sqrt()
        etaQ.append(float(rn / (T * xn + norm_bA)))
        if step == n:
            break
        wH = dec_mv_Ms_outlier(pH, s, [T, T_prime])
        al = rhoH / dec_dot(pH, wH)
        xH = [xi + al * pi for xi, pi in zip(xH, pH)]
        rH = [ri - al * wi for ri, wi in zip(rH, wH)]
        rn_new = dec_dot(rH, rH)
        be = rn_new / rhoH
        pH = [ri + be * pi for ri, pi in zip(rH, pH)]
        rhoH = rn_new

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.8, 4.4), gridspec_kw={"width_ratios": [1.15, 1.0]})

    steps = np.arange(n + 1)
    etaA_clip = np.maximum(etaA, 1e-20)
    ax1.semilogy(steps[:-1], etaA_clip[:-1], color=NAVY, lw=1.9, marker="o", markersize=3.2, markevery=4,
                 label=r"Exact CG on $A = M_{40} \oplus [6]$")
    ax1.semilogy([n - 1, n], [etaA_clip[-2], 1e-19], color=NAVY, lw=1.4, ls="--")
    ax1.scatter([n], [1.6e-19], marker="v", color=NAVY, s=45, zorder=6)
    ax1.text(n - 1.2, 3.2e-18, r"$\eta_n = 0$" + "\n(exact termination)", fontsize=7.8, color=NAVY, ha="right")

    ax1.semilogy(steps, etaQ, color=TERRA, lw=2.2, label=r"$Q$-projected twin-outlier trajectory ($H \to \mathbb{R}^n$)")
    ax1.scatter([n], [etaQ[-1]], color=TERRA, edgecolor="black", s=45, zorder=7)
    ax1.annotate(
        rf"Step $n={n}$:" + "\n" + rf"$\eta_n \approx {etaQ[-1]:.1e}$",
        xy=(n, etaQ[-1]), xytext=(n - 11.5, 4.5e-2),
        fontsize=7.8, color="#6B1D12",
        bbox=dict(boxstyle="round,pad=0.20", fc="#FFF5F3", ec=TERRA, alpha=0.95),
        arrowprops=dict(arrowstyle="->", color=TERRA, lw=1.0),
    )
    lb = 0.0337 * (s ** (-1.5))
    ax1.axhline(lb, color=GOLD, lw=1.6, ls="--", label=r"Thm. H.1+ lower bound $0.0337\,s^{-3/2}$")

    ax1.set_xlim(0, n + 1.8)
    ax1.set_ylim(1e-19, 1.8)
    ax1.set_xlabel(r"CG iteration $j$")
    ax1.set_ylabel(r"Backward error $\eta(x_j; A, b)$")
    ax1.set_title(r"(a) Hijacking Exact Termination ($s=40,\,T=6,\,\mu=0$)")
    ax1.grid(True, which="both", linestyle=":")
    ax1.legend(loc="lower left", fontsize=7.9, frameon=True, framealpha=0.94)

    # --- Panel (b): Spectral anatomy of H ---
    ks = np.arange(s)
    bulk_eigs = 2.0 - 2.0 * np.cos((ks + 0.5) * np.pi / (s + 0.5))
    y_spec = 1.12
    ax2.plot(bulk_eigs, np.full_like(bulk_eigs, y_spec), "|", color=TEAL, markersize=15, markeredgewidth=1.3,
             label=r"Bulk $\sigma(M_s) \subset (0, 4)$ ($s$ eigenvalues)")
    ax2.plot([6.0], [y_spec], "o", color=NAVY, markersize=8.5, label=r"Original outlier $T = 6$ (weight $1$)")
    ax2.plot([6.14], [y_spec], "D", color=TERRA, markersize=7.2,
             label=r"Phantom twin $T' = 6 + \tau$ (weight $\sigma$)")

    ax2.axvspan(0.0, 4.0, ymin=0.40, ymax=0.72, color=TEAL, alpha=0.10)
    ax2.annotate("", xy=(6.0, 1.44), xytext=(6.0, 1.19), arrowprops=dict(arrowstyle="<-", color=NAVY, lw=1.2))
    ax2.text(4.85, 1.57, r"Degree-$n$ CG spends one root" + "\n" + r"on $\{T, T'\}$ instead of killing $M_s$",
             fontsize=8.2, color=NAVY, ha="center",
             bbox=dict(boxstyle="round,pad=0.24", fc="#F7FAFC", ec=TEAL, alpha=0.95))

    ax2.annotate(
        r"Zoom: separation $\tau = \frac{u^2}{1024 n}$" + "\n" + r"indistinguishable to $u$-rounded $w_i$",
        xy=(6.07, y_spec - 0.05), xytext=(5.05, 0.72),
        fontsize=7.9, color="#6B1D12", ha="center",
        bbox=dict(boxstyle="round,pad=0.22", fc="#FFF5F3", ec=TERRA, alpha=0.95),
        arrowprops=dict(arrowstyle="->", color=TERRA, lw=1.1),
    )

    ax2.set_xlim(-0.2, 6.7)
    ax2.set_ylim(0.15, 1.92)
    ax2.set_yticks([])
    ax2.set_xlabel(r"Spectrum $\lambda$")
    ax2.set_title(r"(b) Spectral Anatomy of $H = (M_s + \mu I_s) \oplus [T] \oplus [T']$")
    ax2.spines["left"].set_visible(False)
    ax2.spines["right"].set_visible(False)
    ax2.spines["top"].set_visible(False)
    ax2.grid(True, axis="x", linestyle=":")
    ax2.legend(loc="lower left", fontsize=7.8, frameon=True, framealpha=0.94)

    fig.tight_layout()
    fig.savefig(os.path.join(OUT_DIR, "fig5_two_outlier_hijack.pdf"), bbox_inches="tight", pad_inches=0.06)
    plt.close(fig)


def fig6_frontier_diagnostics() -> None:
    s3, K0_3, mu2_3 = 100, 4000.0, 1e-3
    n3 = s3 + 2
    b3 = np.zeros(n3, dtype=np.float64)
    b3[0] = 0.5 * mu2_3
    b3[s3] = mu2_3
    b3[s3 + 1] = 1e-6 * mu2_3

    def mv3(v: np.ndarray) -> np.ndarray:
        out = np.zeros_like(v)
        scale = 4.0 * K0_3
        out[0] = (v[0] - v[1]) / scale
        out[1:s3 - 1] = (-v[0:s3 - 2] + 2.0 * v[1:s3 - 1] - v[2:s3]) / scale
        out[s3 - 1] = (-v[s3 - 2] + v[s3 - 1]) / scale
        out[s3] = mu2_3 * v[s3]
        out[s3 + 1] = v[s3 + 1]
        return out

    x = np.zeros(n3, dtype=np.float64)
    r = b3.copy()
    p = b3.copy()
    rho = float(np.dot(r, r))
    ss, al_list, x_mu, diffs, rel_ratio = [], [], [], [], []
    m_vals = list(range(1, 26))

    for k in range(26):
        sv = float(np.linalg.norm(r))
        ss.append(sv)
        if k >= 1:
            ad = np.array([
                1.0 / al_list[i] + (0.0 if i == 0 else ((ss[i] / ss[i - 1]) ** 2) / al_list[i - 1])
                for i in range(k)
            ])
            bd = np.array([ss[i + 1] / (al_list[i] * ss[i]) for i in range(k - 1)])
            Jk = np.diag(ad)
            if k > 1:
                Jk += np.diag(bd, 1) + np.diag(bd, -1)
            rhs_e0 = np.zeros(k)
            rhs_e0[0] = ss[0]
            xt = np.linalg.solve(Jk, rhs_e0)
            nx2 = float(np.dot(x, x))
            nxt2 = float(np.dot(xt, xt))
            diffs.append(nx2 - nxt2)
            rel_ratio.append(math.sqrt(nx2 / nxt2))
            x_mu.append(float(x[s3]))
        w = mv3(p)
        al = rho / float(np.dot(p, w))
        al_list.append(al)
        x = x + al * p
        r = r - al * w
        rn = float(np.dot(r, r))
        be = rn / rho
        p = r + be * p
        rho = rn

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.8, 4.4))

    ax1.plot(m_vals, diffs, color=TERRA, lw=2.1, marker="o", markersize=3.8,
             label=r"$\|x_m\|_2^2 - \|\tilde{x}_m\|_2^2$ (additive breakdown)")
    ax1.axvline(15, color=SLATE, ls=":", lw=1.3)
    ax1.text(14.5, -0.90, r"$\mu' = 10^{-3}$ converges" + "\n" + r"($m = 15$)",
             fontsize=7.7, color=SLATE, ha="right",
             bbox=dict(boxstyle="round,pad=0.16", fc="white", ec="none", alpha=0.85))
    ax1.scatter([19], [diffs[18]], color=TERRA, edgecolor="black", s=55, zorder=7)
    ax1.annotate(
        rf"$m=19$: {diffs[18]:.4f}" + "\n" + rf"($x_{{19}}(\mu') = {x_mu[18]:.4f}$)",
        xy=(19, diffs[18]), xytext=(10.2, -1.62),
        fontsize=8.0, color="#6B1D12",
        bbox=dict(boxstyle="round,pad=0.22", fc="white", ec=TERRA, alpha=0.94),
        arrowprops=dict(arrowstyle="->", color=TERRA, lw=1.0),
    )
    top_y = max(0.85, max(diffs) + 0.15)
    ax1.set_xlim(1, 25.5)
    ax1.set_ylim(-2.15, top_y)
    ax1.set_xlabel(r"Iteration $m$ (IEEE $\mathrm{float64}$)")
    ax1.set_ylabel(r"$\|x_m\|_2^2 - \|\tilde{x}_m\|_2^2$", color=TERRA)
    ax1.tick_params(axis="y", labelcolor=TERRA)
    ax1.grid(True, linestyle=":")

    ax1_r = ax1.twinx()
    ax1_r.plot(m_vals, rel_ratio, color=TEAL, lw=1.8, ls="--",
               label=r"Ratio $\|x_m\|_2 / \|\tilde{x}_m\|_2$ (relative stability)")
    ax1_r.set_ylabel(r"Relative norm ratio $\|x_m\|_2 / \|\tilde{x}_m\|_2$", color=TEAL)
    ax1_r.tick_params(axis="y", labelcolor=TEAL)
    ax1_r.set_ylim(0.82, 1.07)

    lines_1, labels_1 = ax1.get_legend_handles_labels()
    lines_2, labels_2 = ax1_r.get_legend_handles_labels()
    ax1.legend(lines_1 + lines_2, labels_1 + labels_2, loc="lower left", fontsize=7.6, frameon=True, framealpha=0.94)
    ax1.set_title(r"(a) Track 2A: Ghost Refutation of Additive Norm Stability")

    deltas = np.array([0.05, 0.10, 0.25, 0.50, 1.00])
    ratios = np.array([0.11026, 0.21759, 0.41037, 0.49064, 0.44349])

    d_line = np.linspace(0.0, 0.30, 100)
    ax2.plot(d_line, 2.21 * d_line, color=NAVY, lw=1.5, ls="--", label=r"Linear edge asymptote $\approx 2.21\,\delta$")
    ax2.plot(deltas, ratios, color=TEAL, lw=2.0, marker="s", markersize=5.5,
             label=r"120-digit exact CG on $(M_{n-1}/4)\oplus[1+\delta]\oplus[1+\delta+\tau]$")
    ax2.scatter([0.50], [0.49064], color=GOLD, edgecolor="black", s=95, zorder=8)
    ax2.annotate(
        r"$T=6$ ($\delta = 0.50$): peak $0.491$" + "\n(beats $T=8$ at $0.443$)",
        xy=(0.50, 0.49064), xytext=(0.48, 0.25),
        fontsize=8.1, color="#5C4400",
        bbox=dict(boxstyle="round,pad=0.22", fc="#FFFDF0", ec=GOLD, alpha=0.95),
        arrowprops=dict(arrowstyle="->", color="black", lw=1.0),
    )

    ax2.set_xlim(0.0, 1.08)
    ax2.set_ylim(0.0, 0.64)
    ax2.set_xlabel(r"Normalized spectral edge gap $\delta = T_{\mathrm{norm}} - 1$")
    ax2.set_ylabel(r"Ratio $\eta_n(H) / \eta_0(s - 1)$")
    ax2.set_title(r"(b) Track 2B: Two-Outlier Attenuation as $\delta \to 0$")
    ax2.grid(True, linestyle=":")
    ax2.legend(loc="upper left", fontsize=7.8, frameon=True, framealpha=0.94)

    fig.tight_layout()
    fig.savefig(os.path.join(OUT_DIR, "fig6_frontier_diagnostics.pdf"), bbox_inches="tight", pad_inches=0.06)
    plt.close(fig)


if __name__ == "__main__":
    print("Generating Figure 1 (3D + 2D phase diagram)...")
    fig1_3d_phase_space()
    print("Generating Figure 2 (3D precision complexity surface)...")
    fig2_3d_precision_surface()
    print("Generating Figure 4 (Branch 1 & Branch 2 polynomials)...")
    fig4_polynomials()
    print("Generating Figure 5 (Two-outlier hijack & spectrum)...")
    fig5_two_outlier_hijack()
    print("Generating Figure 6 (Track 2A ghost & Track 2B edge scaling)...")
    fig6_frontier_diagnostics()
    print(f"All 5 vector PDF figures saved to {OUT_DIR}")
