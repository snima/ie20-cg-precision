"""Generate 6 cohesive, Tufte/SIAM-grade scientific-art figures for
'Ghostbusters of the Krylov Cliff: Closing the Precision Phase Transition of Conjugate Gradients (IE-20)'.
Author: Nima Sahraneshinsamani
"""
import math
import os
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import FancyBboxPatch
from mpl_toolkits.mplot3d import Axes3D  # noqa: F401

sys.path.insert(0, "/home/nima/Downloads/work_on_open_problems_v1/IE-20-cg-precision/code")
import tp_diagnostics_and_witness as base
import tp_w2star_repaired_and_jn as s8

OUT_DIR = "/home/nima/Downloads/work_on_open_problems_v1/IE-20-cg-precision/release-ie20-final/figures"
os.makedirs(OUT_DIR, exist_ok=True)

# Cohesive Editorial Color Palette (Print-safe, Colorblind-friendly, High-contrast Light Theme)
NAVY = "#1b365d"
TEAL = "#2a7b88"
VERMILION = "#c84b31"
OCHRE = "#c68b1f"
SLATE = "#475569"
LIGHT_BG = "#fafaf8"
GRID_COL = "#e2e8f0"
CREAM_SHADE = "#f6eed9"
MINT_SHADE = "#e3f2ec"

# Custom perceptual editorial colormap (Ivory -> Mist Teal -> Deep Navy)
EDITORIAL_CMAP = LinearSegmentedColormap.from_list(
    "editorial_ocean",
    ["#f8f6ee", "#d9ece8", "#8bc4c8", "#3b8498", "#1f4e79", "#13294b"],
    N=256,
)

plt.rcParams.update({
    "figure.facecolor": "white",
    "axes.facecolor": LIGHT_BG,
    "axes.edgecolor": "#334155",
    "axes.linewidth": 0.85,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "grid.color": GRID_COL,
    "grid.linestyle": "-",
    "grid.linewidth": 0.65,
    "font.family": "serif",
    "font.size": 9.8,
    "axes.titlesize": 11.0,
    "axes.titleweight": "bold",
    "axes.labelsize": 9.8,
    "xtick.color": "#334155",
    "ytick.color": "#334155",
    "legend.frameon": True,
    "legend.facecolor": "white",
    "legend.edgecolor": "#cbd5e1",
    "legend.framealpha": 0.94,
    "savefig.dpi": 300,
    "savefig.bbox": "tight",
})


def save_fig(fig, stem):
    fig.savefig(os.path.join(OUT_DIR, f"{stem}.pdf"))
    fig.savefig(os.path.join(OUT_DIR, f"{stem}.png"))
    plt.close(fig)


def make_fig1_phase_landscape():
    """Figure 1 (Section 1): Sculptural 3D Precision Phase Surface + 2D Atlas."""
    fig = plt.figure(figsize=(12.4, 4.9))

    ax3d = fig.add_subplot(1, 2, 1, projection="3d")
    ax3d.set_facecolor("white")
    n_ref, L_ref = 256.0, 28.0
    log_nu = np.linspace(-1.5, 1.5, 96)
    sigma = np.linspace(-0.75, 1.15, 96)
    LN, SG = np.meshgrid(log_nu, sigma)
    NU = 10.0 ** LN
    P_over_L = 1.0 + (n_ref / L_ref) * np.minimum(1.0, np.sqrt(np.maximum(SG, 0.0) / (1.0 + NU)))

    surf = ax3d.plot_surface(
        LN, SG, P_over_L,
        cmap=EDITORIAL_CMAP, edgecolor="none", alpha=0.94, antialiased=True, rstride=2, cstride=2
    )
    # Subtle contour lines on floor for architectural depth
    ax3d.contour(LN, SG, P_over_L, zdir="z", offset=0.8, levels=8, colors="#94a3b8", linewidths=0.55, alpha=0.65)
    # Exact cliff ridge sigma = 0
    ax3d.plot(log_nu, np.zeros_like(log_nu), np.ones_like(log_nu) + 0.06,
              color=VERMILION, linewidth=2.5, zorder=10)

    ax3d.set_zlim(0.8, 10.5)
    ax3d.set_xlabel(r"$\log_{10}(\nu) = \log_{10}(n/\sqrt{K})$", labelpad=8)
    ax3d.set_ylabel(r"Cliff slack $\sigma = \ln(E_{n+1}(K)/\varepsilon)$", labelpad=8)
    ax3d.set_zlabel(r"Precision $P_{\mathrm{CG}}/L$", labelpad=6)
    ax3d.set_title(r"(a) 3D Precision Phase Surface ($n=256,\ L=28$)", pad=10, color=NAVY)
    ax3d.view_init(elev=24, azim=-126)
    for pane in (ax3d.xaxis.pane, ax3d.yaxis.pane, ax3d.zaxis.pane):
        pane.fill = False
        pane.set_edgecolor("#e2e8f0")
    cbar = fig.colorbar(surf, ax=ax3d, shrink=0.60, pad=0.07, aspect=15)
    cbar.set_label(r"$P_{\mathrm{CG}}/L$", color=NAVY)
    cbar.outline.set_edgecolor("#cbd5e1")

    ax2 = fig.add_subplot(1, 2, 2)
    ax2.contourf(LN, SG, P_over_L, levels=20, cmap=EDITORIAL_CMAP, alpha=0.86)
    ax2.contour(LN, SG, P_over_L, levels=10, colors="white", linewidths=0.45, alpha=0.55)
    ax2.axvline(0.0, color=SLATE, linestyle=":", linewidth=1.0, alpha=0.7)
    ax2.axhline(0.0, color=VERMILION, linestyle="-", linewidth=2.4,
                label=r"Exact Cliff $\varepsilon = E_{n+1}(K)$")

    sig_cross = (L_ref / n_ref) ** 2 * (1.0 + 10.0 ** log_nu)
    ax2.plot(log_nu, sig_cross, color=OCHRE, linestyle="--", linewidth=2.0,
             label=r"Floor/Ramp Crossover $n\sqrt{\sigma_+/(1+\nu)} = L$")

    call = dict(boxstyle="round,pad=0.32", facecolor="white", edgecolor="#94a3b8", alpha=0.93, linewidth=0.8)
    ax2.text(0.0, -0.39, "LOGARITHMIC FLOOR\n" + r"$P_{\mathrm{CG}} = \Theta(L)$  ($\sigma \leq 0$)",
             ha="center", va="center", fontsize=9.0, fontweight="bold", color=NAVY, bbox=call)
    ax2.text(-0.92, 0.72, r"$\nu \to 0$  ($K \gg n^2$)" + "\n" + r"$L + n\sqrt{\sigma_+}$" + "\nRelative Balance",
             ha="center", va="center", fontsize=8.4, color="#0f172a", bbox=call)
    ax2.text(0.92, 0.72, r"$\nu \to \infty$  ($K \ll n^2$)" + "\n" + r"$L + \sqrt{n\sqrt{K}\,\sigma_+}$" + "\nDual KL Flow",
             ha="center", va="center", fontsize=8.4, color="#0f172a", bbox=call)
    ax2.text(0.0, 0.34, r"$K \approx n^2$:" + "\n" + r"$\Theta(L + n\sqrt{\sigma_+})$",
             ha="center", va="center", fontsize=8.6, fontweight="bold", color=NAVY, bbox=call)

    ax2.set_xlim(-1.5, 1.5)
    ax2.set_ylim(-0.75, 1.15)
    ax2.set_xlabel(r"$\log_{10}(\nu) = \log_{10}(n/\sqrt{K})$")
    ax2.set_ylabel(r"Signed log-slack $\sigma = \ln(E_{n+1}(K)/\varepsilon)$")
    ax2.set_title(r"(b) Complete Phase Atlas Across All $(n, K, \varepsilon)$", color=NAVY)
    ax2.grid(True, alpha=0.45)
    ax2.legend(loc="lower right", fontsize=8.1)

    fig.tight_layout()
    save_fig(fig, "fig1_phase_landscape")


def make_fig2_exact_horizon_anatomy():
    """Figure 2 (Section 6): Real Exact-Arithmetic Horizon E_n(K) across nu = n/sqrt(K)."""
    n = 32
    nus = np.array([0.25, 0.5, 0.75, 1.0, 1.5, 2.0, 3.0, 4.0])
    E_vals = []
    asymp_cheb = []
    y_prev = None
    for nu in nus:
        K = (n / nu) ** 2
        En, yn, _, _, _ = base.solve_En(n, K, h=0.0, y0=y_prev, maxiter=1200)
        y_prev = yn
        E_vals.append(En)
        xi = 2.0 * math.atanh(1.0 / math.sqrt(K))
        asymp_cheb.append(math.sqrt(8.0) * math.exp(math.pi / 4.0) * (K ** -0.75) * math.exp(-n * xi))

    E_vals = np.array(E_vals)
    asymp_cheb = np.array(asymp_cheb)

    # Also compute optimal measure at n=48, K=3n^2
    _, y48, _, _, _ = base.solve_En(48, 3.0 * 48 * 48, h=0.0, maxiter=1200)
    lam48, nu48 = base.chain_to_measure_eigh(*base.parts(y48, 48))

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.8, 4.2))

    # Panel (a): Normalized cliff E_n(K) * n^{3/2} vs nu = n/sqrt(K)
    ax1.semilogy(nus, E_vals * (n ** 1.5), "o-", color=NAVY, linewidth=2.2, markersize=6.2,
                 label=r"Exact optimum $n^{3/2} E_n(K)$ ($n=32$)")
    ax1.semilogy(nus[3:], asymp_cheb[3:] * (n ** 1.5), "--", color=VERMILION, linewidth=1.9,
                 label=r"Chebyshev asymptote $\sqrt{8}e^{\pi/4}\nu^{3/2}e^{-n\xi}$")
    ax1.axhline(3.43, color=SLATE, linestyle=":", linewidth=1.3, label=r"Universal cap $3.43$")
    ax1.axvspan(0.25, 1.0, color=CREAM_SHADE, alpha=0.5, label=r"Plateau $\nu \leq 1$ ($E_n \sim n^{-3/2}$)")
    ax1.set_xlabel(r"Aspect ratio $\nu = n/\sqrt{K}$")
    ax1.set_ylabel(r"Scaled horizon $n^{3/2} E_n(K)$ (log scale)")
    ax1.set_title(r"(a) Exact-Arithmetic Horizon $E_n(K)$ Across Regimes", color=NAVY)
    ax1.grid(True, which="both", alpha=0.45)
    ax1.legend(loc="lower left", fontsize=8.0)

    # Panel (b): Spectral measure of the E_48(3*48^2) optimizer
    ax2.stem(lam48, nu48, linefmt=TEAL, markerfmt="o", basefmt=" ")
    plt.setp(ax2.collections[0], linewidth=1.2, alpha=0.85)
    plt.setp(ax2.lines[0], markersize=3.8, color=NAVY)
    ax2.set_yscale("log")
    ax2.set_ylim(1e-6, 0.35)
    ax2.set_xlim(-0.02, 1.03)
    ax2.set_xlabel(r"Eigenvalue $\lambda_i \in [1/K, 1]$")
    ax2.set_ylabel(r"Spectral weight $\nu_i$ (log scale)")
    ax2.set_title(r"(b) Extremal Spectral Measure $\mu_{48}^*$ ($K = 3n^2$)", color=NAVY)
    ax2.grid(True, which="both", alpha=0.45)
    ax2.text(0.50, 0.14, "Dense interior arc\n+ smooth top edge", ha="center", va="center",
             fontsize=8.3, color=NAVY,
             bbox=dict(boxstyle="round,pad=0.28", facecolor="white", edgecolor="#cbd5e1", alpha=0.92))

    fig.tight_layout()
    save_fig(fig, "fig2_exact_horizon_anatomy")


def make_fig3_kkt_chain_profile():
    """Figure 3 (Section 13 / Doob-Harnack): KKT Chain Profile (n*p_i^2, n*C_i, n*L_i) at n=64, 128."""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.8, 4.2))

    for n, col, ls in [(64, TEAL, "--"), (128, NAVY, "-")]:
        m = n + 1
        K = 3.0 * n * n
        _, y, _, _, _ = base.solve_En(m, K, h=0.0, maxiter=1500)
        s, d = base.parts(y, m)
        w, alpha, beta, _, _ = s8.recover_kkt_duals(y, m, K)
        B_pos, _, off_B = s8.build_jacobi(s, d)
        _, evecs = np.linalg.eigh(B_pos)
        p = evecs[:, -1]
        if p[0] < 0:
            p = -p
        v2 = evecs[:, -2]
        C_edge = off_B * p[:-1] * p[1:]
        z_vec = math.sqrt(2.0 * alpha) * s * p
        a_vec = math.sqrt(2.0 * alpha) * np.array([
            (s[i] * p[i] + (s[i + 1] * p[i + 1] if i + 1 < m else 0.0)) / d[i]
            for i in range(m)
        ])
        L_vec = np.array([a_vec[i - 1] * z_vec[i] for i in range(1, m)])

        t_node = np.linspace(0.0, 1.0, m)
        t_edge = np.linspace(0.0, 1.0, m - 1)
        ax1.plot(t_node[1:], n * (p[1:] ** 2), linestyle=ls, color=col, linewidth=2.0,
                 label=rf"$n\,\mathbf{{p}}_i^2$ ($n={n}$)")
        ax1.plot(t_edge[1:], n * C_edge[1:], linestyle=":", color=col, linewidth=1.7, alpha=0.85,
                 label=rf"$n\,C_i$ ($n={n}$)")
        ax2.plot(t_edge, n * L_vec, linestyle=ls, color=col, linewidth=2.0,
                 label=rf"$n\,L_i = n a_{{i-1}} z_i$ ($n={n}$)")
        if n == 128:
            ax2.plot(t_node[1:], n * (v2[1:] ** 2), linestyle="-", color=VERMILION, linewidth=1.8, alpha=0.9,
                     label=r"Second eigenvector $n\,(v_i^{(m-1)})^2$ ($n=128$)")

    ax1.axvspan(0.25, 1.0, color=MINT_SHADE, alpha=0.45)
    ax1.set_xlabel(r"Normalized chain position $i/n$")
    ax1.set_ylabel("Scaled Perron & conductance profile")
    ax1.set_title(r"(a) Flat Bulk Conductances & Perron Density ($K=3n^2$)", color=NAVY)
    ax1.set_ylim(0, 1.85)
    ax1.grid(True, alpha=0.45)
    ax1.legend(loc="lower right", fontsize=8.0, ncol=2)

    ax2.set_xlabel(r"Normalized chain position $i/n$")
    ax2.set_ylabel("Scaled KKT weight & 2nd eigenvector")
    ax2.set_title(r"(b) Uniform KKT Balance $n L_i$ & Delocalized $v^{(m-1)}$", color=NAVY)
    ax2.set_ylim(0, 3.6)
    ax2.grid(True, alpha=0.45)
    ax2.legend(loc="upper left", fontsize=8.0)

    fig.tight_layout()
    save_fig(fig, "fig3_kkt_chain_profile")


def make_fig4_xae_split_mitosis():
    """Figure 4 (Section 15): Refined Art-Science X-AE-Split Perron Mitosis."""
    n = 64
    m = n + 1
    K = 3.0 * n * n
    h = (14.0 / n) ** 2
    K0 = (1.0 - 4.0 * h) * K
    _, ym0, _, _, _ = base.solve_En(m, K0, h=0.0, maxiter=1500)
    s, d = base.parts(ym0, m)
    B_pos, _, off_B = s8.build_jacobi(s, d)
    _, evecs = np.linalg.eigh(B_pos)
    v = evecs[:, -1]
    if v[0] < 0:
        v = -v
    C_edge = off_B * v[:-1] * v[1:]

    l_idx, r_idx = n // 4, (3 * n) // 4
    D_star = float(np.sum(1.0 / C_edge[l_idx:r_idx]))
    zeta = np.zeros(m)
    for i in range(l_idx, r_idx):
        zeta[i + 1] = zeta[i] + 1.0 / (C_edge[i] * D_star)
    zeta[r_idx:] = 1.0

    f = np.exp(-24.0 * np.sin(math.pi * zeta) ** 2)
    vf = v * f
    mu = (B_pos @ vf) / vf
    Dm_inv_sqrt = np.diag(1.0 / np.sqrt(mu))
    B_tilde = Dm_inv_sqrt @ B_pos @ Dm_inv_sqrt

    cut_k = int(np.searchsorted(zeta, 0.5))
    d_R = np.ones(m); d_R[cut_k:] = 1.0 + 1e-8
    DR_inv_sqrt = np.diag(1.0 / np.sqrt(d_R))
    B_hat = DR_inv_sqrt @ B_tilde @ DR_inv_sqrt
    evals_h, evecs_h = np.linalg.eigh(B_hat)
    vL = np.abs(evecs_h[:, -1])
    vR = np.abs(evecs_h[:, -2])

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.8, 4.2))
    idx = np.arange(m)

    ax1.semilogy(idx, np.maximum(v, 1e-22), color=SLATE, linestyle="--", linewidth=1.4,
                 label=r"Original Perron $v$")
    ax1.semilogy(idx, np.maximum(vL, 1e-22), color=NAVY, linewidth=2.2,
                 label=r"Left twin $|v_L|$ ($\lambda_L = 1$)")
    ax1.semilogy(idx, np.maximum(vR, 1e-22), color=VERMILION, linewidth=2.2,
                 label=r"Right twin $|v_R|$ ($\lambda_R = 1-\tau$)")
    ax1.axvspan(l_idx, r_idx, color=CREAM_SHADE, alpha=0.55, label=r"Resistance barrier $[n/4, 3n/4]$")
    ax1.axvline(cut_k, color="#0f172a", linestyle=":", linewidth=1.2)
    ax1.set_ylim(1e-18, 1.0)
    ax1.set_xlim(0, m - 1)
    ax1.set_xlabel("Chain coordinate $i$")
    ax1.set_ylabel("Eigenvector magnitude (log scale)")
    ax1.set_title(r"(a) \texttt{X-AE-Split} Perron Mitosis ($n=64,\ K=3n^2$)", color=NAVY)
    ax1.grid(True, which="both", alpha=0.4)
    ax1.legend(loc="lower center", fontsize=8.0)

    ax2.plot(idx, (mu - 1.0) * 1e2, color=TEAL, linewidth=2.1, label=r"$10^2(\mu_i - 1)$")
    ax2.axhline(0.0, color="#94a3b8", linewidth=0.8)
    ax2.fill_between(idx, 0, (mu - 1.0) * 1e2, color=TEAL, alpha=0.16)
    ax2.axvspan(l_idx, r_idx, color=CREAM_SHADE, alpha=0.45)
    ax2.set_xlim(0, m - 1)
    ax2.set_xlabel("Chain coordinate $i$")
    ax2.set_ylabel(r"Relative mass distortion $10^2(\mu_i - 1)$")
    ax2.set_title(r"(b) Smooth $O((p/n)^2)$ Mass Cost & Spectral Gap", color=NAVY)
    ax2.grid(True, alpha=0.45)
    gap_txt = (
        f"Computed spectrum ($n=64$):\n"
        f"$1 - \\lambda_L = 0$\n"
        f"$1 - \\lambda_R = {1.0 - evals_h[-2]:.2e}$\n"
        f"$1 - \\lambda_3 = {1.0 - evals_h[-3]:.2e}$ ($\\Theta(n^{{-2}})$)\n"
        f"$\\max |v_L v_R| = {float(np.max(vL[:-1]*vR[1:])):.1e}$"
    )
    ax2.text(0.97, 0.95, gap_txt, transform=ax2.transAxes, ha="right", va="top", fontsize=8.2,
             bbox=dict(boxstyle="round,pad=0.32", facecolor="white", edgecolor="#94a3b8", alpha=0.95))
    ax2.legend(loc="lower left", fontsize=8.2)

    fig.tight_layout()
    save_fig(fig, "fig4_xae_split_mitosis")


def make_fig5_binomial_sieve():
    """Figure 5 (Section 16): Binomial-Sieve Filter + Live p-bit Rounded CG Verification."""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.8, 4.2))

    x = np.linspace(0.0, 1.0, 400)
    for r, col in zip([16, 32, 64], [TEAL, NAVY, VERMILION]):
        j_min = math.ceil(r / 4)
        F_vals = sum(math.comb(r, j) * (x ** j) * ((1.0 - x) ** (r - j)) for j in range(j_min, r + 1))
        ax1.plot(x, F_vals, color=col, linewidth=2.1, label=rf"$F_r(x)$, $r={r}$ ($1-F \leq {0.8919**r:.1e}$)")

    ax1.axvspan(0.5, 1.0, color=MINT_SHADE, alpha=0.6, label=r"Passband $x = \frac{\lambda}{\lambda+t} \in [\frac{1}{2}, 1]$")
    ax1.axvline(0.5, color=TEAL, linestyle="--", linewidth=1.2)
    ax1.set_xlim(0.0, 1.0); ax1.set_ylim(-0.04, 1.06)
    ax1.set_xlabel(r"Spectral variable $x = \lambda / (\lambda + t)$")
    ax1.set_ylabel(r"Filter response $F_r(x)$")
    ax1.set_title(r"(a) Binomial-Sieve Filter Removing $(\ln n)^2$", color=NAVY)
    ax1.grid(True, alpha=0.45)
    ax1.legend(loc="lower right", fontsize=8.0)

    labels = ["n=32\np=15\n(3n²)", "n=32\np=20\n(3n²)", "n=32\np=25\n(3n²)",
              "n=64\np=18\n(3n²)", "n=64\np=24\n(3n²)", "n=64\np=30\n(3n²)",
              "n=64\np=24\n(n³)", "n=64\np=30\n(n³)"]
    eq7_f23 = [0.0267, 0.0014, 0.0002, 0.0057, 0.0003, 0.00003, 0.5502, 0.0987]
    corner = [1.9e-7, 1.9e-7, 1.1e-8, 2.8e-9, 2.8e-9, 7.6e-11, 2.83e-9, 7.56e-11]
    xp = np.arange(len(labels))

    ax2.semilogy(xp[:6], eq7_f23[:6], "o-", color=NAVY, linewidth=2.0, markersize=6.0,
                 label=r"Single-row ratio ($K=3n^2$)")
    ax2.semilogy(xp[6:], eq7_f23[6:], "s-", color=VERMILION, linewidth=2.0, markersize=6.8,
                 label=r"Binomial-Sieve ratio ($K=n^3$)")
    ax2.semilogy(xp[6:], corner[6:], "^--", color=TEAL, linewidth=1.8, markersize=6.8,
                 label=r"Corner $t|e^\top(J+\frac{t}{2}I)^{-1}e_0|$ ($K=n^3$)")
    ax2.axhline(1.0, color=OCHRE, linestyle=":", linewidth=1.7, label=r"Theoretical $O(1)$ ceiling")

    ax2.set_xticks(xp); ax2.set_xticklabels(labels, fontsize=7.6)
    ax2.set_ylim(1e-12, 5.0)
    ax2.set_ylabel("Observed ratio (log scale)")
    ax2.set_title("(b) Live $p$-Bit Rounded CG Verification", color=NAVY)
    ax2.grid(True, which="both", alpha=0.4)
    ax2.legend(loc="lower left", fontsize=7.9)

    fig.tight_layout()
    save_fig(fig, "fig5_binomial_sieve")


def make_fig6_relative_balance_and_map():
    """Figure 6 (Section 18): Relative-Balance Stability up to K=n^4 + SIAM-Style Dependency Diagram."""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.4, 4.35), gridspec_kw={"width_ratios": [1.0, 1.12]})

    # Panel (a): Clean Tufte-style scaling plot with direct right-edge labels (no clutter)
    ns = np.array([32, 64, 96])
    data_minL = {"n^2 ln n": [0.6232, 0.6360, 0.6432], "n^3": [0.5594, 0.5815, 0.5930], "n^4": [0.5526, 0.5780, 0.5906]}
    data_maxL = {"n^2 ln n": [1.6453, 1.6864, 1.6814], "n^3": [1.5509, 1.6131, 1.6284], "n^4": [1.5414, 1.6108, 1.6290]}
    data_dH = {"n^2 ln n": [0.2976, 0.2736, 0.2557], "n^3": [0.3349, 0.3192, 0.3077], "n^4": [0.3397, 0.3240, 0.3125]}

    for reg, (col, mk) in {"n^2 ln n": (NAVY, "o"), "n^3": (TEAL, "s"), "n^4": (VERMILION, "^")}.items():
        ax1.plot(ns, data_maxL[reg], f"{mk}-", color=col, linewidth=1.9, markersize=5.5, label=rf"$K = {reg}$")
        ax1.plot(ns, data_minL[reg], f"{mk}--", color=col, linewidth=1.45, markersize=4.8, alpha=0.88)
        ax1.plot(ns, data_dH[reg], f"{mk}:", color=col, linewidth=1.45, markersize=4.6, alpha=0.82)

    ax1.fill_between([30, 98], 0.54, 1.70, color="#f1f5f9", alpha=0.75, zorder=0)
    ax1.text(98.5, 1.64, r"$n\max_i L_i$", va="center", ha="left", fontsize=8.5, fontweight="bold", color=NAVY)
    ax1.text(98.5, 0.61, r"$n\min_i L_i$", va="center", ha="left", fontsize=8.5, fontweight="bold", color=NAVY)
    ax1.text(98.5, 0.29, r"$\sum |\Delta\mathcal{H}_i|/L_i$", va="center", ha="left", fontsize=8.3, color=SLATE)
    ax1.text(64, 1.12, r"Uniform KKT band $nL_i \in [0.55, 1.69]$", ha="center", va="center",
             fontsize=8.3, color=SLATE, style="italic")

    ax1.set_xlim(28, 118)
    ax1.set_xticks(ns)
    ax1.set_ylim(0.0, 2.02)
    ax1.set_xlabel("Dimension $n$")
    ax1.set_ylabel("Dimensionless KKT invariants")
    ax1.set_title(r"(a) Relative-Balance Stability ($K = n^2\ln n,\, n^3,\, n^4$)", color=NAVY)
    ax1.grid(True, alpha=0.45)
    ax1.legend(loc="upper left", fontsize=8.0, frameon=True, ncol=3, columnspacing=0.9, handlelength=1.6)

    # Panel (b): Pure SIAM / Mathematical Commutative-Dependency Diagram (crisp hairlines, white nodes)
    ax2.axis("off")
    ax2.set_xlim(0, 10.6)
    ax2.set_ylim(0, 10.0)
    ax2.set_title("(b) Asymptotic Glue and Logical Dependency Structure", pad=6, color=NAVY)

    def math_node(x, y, w, h, header, eq, accent=NAVY, bold_border=False):
        lw = 1.35 if bold_border else 0.85
        rect = FancyBboxPatch((x, y), w, h, boxstyle="square,pad=0.0",
                              facecolor="white", edgecolor=accent if bold_border else "#475569", linewidth=lw)
        ax2.add_patch(rect)
        # Subtle 2.5pt left accent rule (classic scientific monograph style)
        bar = FancyBboxPatch((x, y), 0.09, h, boxstyle="square,pad=0.0",
                             facecolor=accent, edgecolor="none")
        ax2.add_patch(bar)
        ax2.text(x + w / 2 + 0.05, y + h * 0.67, header, ha="center", va="center",
                 fontsize=8.3, fontweight="bold", color="#0f172a")
        ax2.text(x + w / 2 + 0.05, y + h * 0.28, eq, ha="center", va="center",
                 fontsize=7.7, color="#334155")

    # Top row: Two analytic engines
    math_node(0.3, 7.65, 4.65, 1.85,
              "Lower Engine: X-Æ-Split (§15)",
              r"$\min_{j\leq n}\eta_j \geq E_{n+1}(K)\,e^{-C(p/n)^2}$", accent=NAVY)
    math_node(5.55, 7.65, 4.75, 1.85,
              r"Upper Engine: $\Phi_{\mathrm{row}} + \Sigma_{\mathrm{bin}}$ (§16)",
              r"$D_w \lesssim \delta^2 + \delta^{3/2}\sqrt{G} + 2^{-10L}$", accent=TEAL)

    # Middle row: Three aspect-ratio regimes along nu = n / sqrt(K)
    math_node(0.3, 4.15, 3.05, 2.05,
              r"Limit $\nu \to 0$ ($K \gg n^2$)",
              r"$|\Delta\mathcal{H}_i|\lesssim L_i e_i^2 \Rightarrow L+n\sqrt{\sigma_+}$", accent=OCHRE)
    math_node(3.75, 4.15, 3.05, 2.05,
              r"Diagonal $\nu \sim 1$ ($K \sim n^2$)",
              r"$\Delta_{\mathrm{edge}} + \Phi_{\mathrm{row}} \Rightarrow L+n\sqrt{\sigma_+}$", accent=NAVY)
    math_node(7.2, 4.15, 3.1, 2.05,
              r"Limit $\nu \to \infty$ ($K \ll n^2$)",
              r"$\sum k'b^*g^*\,\mathrm{kl}\leq 2\mathcal{G} \Rightarrow L+\sqrt{nk\sigma_+}$", accent=VERMILION)

    # Bottom row: Master Theorem
    math_node(0.9, 0.55, 8.8, 2.15,
              r"Master Phase-Transition Law (Theorem $\Pi_{\mathrm{CG}}$, §18)",
              r"$P_{\mathrm{CG}}(n,K,\varepsilon) = \Theta\!\left(L + n\min\left\{1,\ \sqrt{\sigma_+/(1+\nu)}\right\}\right)$   uniformly on $(n,K,\varepsilon)$",
              accent=NAVY, bold_border=True)

    akw = dict(arrowstyle="-|>,head_width=0.16,head_length=0.25", color="#334155", lw=0.95)
    ax2.annotate("", xy=(1.82, 6.24), xytext=(2.2, 7.62), arrowprops=akw)
    ax2.annotate("", xy=(5.27, 6.24), xytext=(3.1, 7.62), arrowprops=akw)
    ax2.annotate("", xy=(5.27, 6.24), xytext=(7.4, 7.62), arrowprops=akw)
    ax2.annotate("", xy=(8.75, 6.24), xytext=(8.3, 7.62), arrowprops=akw)
    for tx in [1.82, 5.27, 8.75]:
        ax2.annotate("", xy=(tx if tx == 5.27 else (3.3 if tx < 5 else 7.2), 2.74), xytext=(tx, 4.12), arrowprops=akw)

    # Clean non-overlapping compactness label placed with white halo between arrows
    ax2.text(5.27, 6.95, r"Compactness over $\nu = n/\sqrt{K} \in [0,\infty]$",
             ha="center", va="center", fontsize=7.5, style="italic", color=SLATE,
             bbox=dict(boxstyle="square,pad=0.15", facecolor="white", edgecolor="none", alpha=0.95))

    fig.tight_layout()
    save_fig(fig, "fig6_relative_balance_and_map")


if __name__ == "__main__":
    make_fig1_phase_landscape()
    make_fig2_exact_horizon_anatomy()
    make_fig3_kkt_chain_profile()
    make_fig4_xae_split_mitosis()
    make_fig5_binomial_sieve()
    make_fig6_relative_balance_and_map()
    print("Generated all 6 scientific-art figures in:", OUT_DIR)
