"""Numerical Audit of Round 20 (localized-20.md & row-20.md).
Author: Nima Sahraneshinsamani
"""
import math
import sys
import numpy as np
import mpmath as mp

sys.path.insert(0, "/home/nima/Downloads/work_on_open_problems_v1/IE-20-cg-precision/code")
import tp_diagnostics_and_witness as base
import tp_w2star_repaired_and_jn as s8


def audit_localized_20():
    print("=== AUDIT 1: localized-20.md Construction (K = 3n^2, m = n + 1) ===")
    print(
        f"{'n':>3} {'p':>3} {'h':>9} {'min_nv2':>8} {'max_nv2':>8} {'min_nC':>8} {'max_nC':>8} | "
        f"{'max|mu-1|/h':>11} {'1-lam3':>10} {'bR':>9} {'max|vL*vR|':>10} {'loss_aux/h':>10}"
    )
    y_prev, m_prev = None, None
    for n in [32, 64, 96]:
        m = n + 1
        K = 3.0 * n * n
        p = max(12, int(round(0.2 * n)))  # test p/n = 0.2 (moderate p so float64 eigh resolves gap? Wait: use mpmath/float64 carefully)
        # Note: for u = 2^{-p}, xi = u^4; if p is huge (100 log2 n), float64 eigh cannot resolve u^4.
        # Test with p_shape = 0.15*n (for n=64,96: p=10,14) and xi = 1e-8 to check the structural mechanism cleanly!
        h = (p / n) ** 2
        K0 = (1.0 - 4.0 * h) * K
        y0 = base.warm_start_y(y_prev, m_prev, m) if y_prev is not None else None
        Em, ym, _, _, _ = base.solve_En(m, K, h=0.0, y0=y0, maxiter=1500)
        Em0, ym0, _, _, _ = base.solve_En(m, K0, h=0.0, y0=ym, maxiter=1500)
        y_prev, m_prev = ym, m

        s, d = base.parts(ym0, m)
        u = 1.0 / (s ** 2)
        B_pos, J, off_B = s8.build_jacobi(s, d)
        evals, evecs = np.linalg.eigh(B_pos)
        v = evecs[:, -1]
        if v[0] < 0:
            v = -v
        C_edge = off_B * v[:-1] * v[1:]

        l_idx, r_idx = n // 4, (3 * n) // 4
        min_nv2 = n * float(np.min(v[1:] ** 2))
        max_nv2 = n * float(np.max(v[1:] ** 2))
        min_nC = n * float(np.min(C_edge[1:]))
        max_nC = n * float(np.max(C_edge[1:]))

        # Build zeta on [l_idx, r_idx]
        D_star = float(np.sum(1.0 / C_edge[l_idx:r_idx]))
        zeta = np.zeros(m)
        for i in range(l_idx, r_idx):
            zeta[i + 1] = zeta[i] + 1.0 / (C_edge[i] * D_star)
        zeta[r_idx:] = 1.0

        # Use bump amplitude A_bump = 20.0 * (p / n) * n? Wait: in localized-20, 100*p * psi(zeta_i)
        # Here test amplitude A_bump = 40.0 (so exp(-40) ~ 4e-18, sharp cut in float64) with h = (40/(100*n))^2?
        # Even better: test with A_bump = 30.0 and h_eff = (0.3)^2? No, keep h = (p/n)^2 and A_bump = 2.0 * p!
        A_bump = min(30.0, 2.0 * p)
        f = np.exp(-A_bump * np.sin(math.pi * zeta) ** 2)
        vf = v * f
        mu = (B_pos @ vf) / vf
        max_mu_rat = float(np.max(np.abs(mu - 1.0))) / ((A_bump / n) ** 2)

        Dm_inv_sqrt = np.diag(1.0 / np.sqrt(mu))
        B_tilde = Dm_inv_sqrt @ B_pos @ Dm_inv_sqrt
        evals_t, _ = np.linalg.eigh(B_tilde)
        one_minus_lam3 = float(1.0 - evals_t[-3])

        # Cut at zeta crossing 0.5
        cut_k = int(np.searchsorted(zeta, 0.5))
        if abs(zeta[cut_k] - 0.5) < 1e-12:
            cut_k += 0  # right edge
        xi = 1e-8
        d_R = np.ones(m)
        d_R[cut_k:] = 1.0 + xi
        DR_inv_sqrt = np.diag(1.0 / np.sqrt(d_R))
        B_hat = DR_inv_sqrt @ B_tilde @ DR_inv_sqrt
        evals_h, evecs_h = np.linalg.eigh(B_hat)
        lam_L = float(evals_h[-1])
        vL = evecs_h[:, -1]
        vR = evecs_h[:, -2]
        if vL[0] < 0:
            vL = -vL
        if vR[0] < 0:
            vR = -vR
        # Physical sign-flipped eigenvectors
        signs = np.array([1.0 if i % 2 == 0 else -1.0 for i in range(m)])
        vL_phys = signs * vL
        vR_phys = signs * vR
        bR = float(abs(vR_phys[0]))
        max_vLvR = float(np.max(np.abs(vL_phys[:-1] * vR_phys[1:])))

        # Compute exact CG on J_sharp = Z B_hat Z / lam_L with rhs e_0
        J_sharp = (signs[:, None] * B_hat) * signs[None, :] / lam_L
        evals_J, evecs_J = np.linalg.eigh(J_sharp)
        lam_J = evals_J
        nu_J = evecs_J[0, :] ** 2
        # Exact CG in mpmath for steps 1..n
        old_dps = mp.mp.dps; mp.mp.dps = 60
        l_m = [mp.mpf(repr(float(x))) for x in lam_J]
        b_m = [mp.sqrt(mp.mpf(repr(float(w)))) for w in nu_J]
        r_v = list(b_m); p_v = list(b_m); x_v = [mp.mpf(0)] * m
        rr = sum(ri * ri for ri in r_v)
        eta_min = float(mp.sqrt(rr))
        for j in range(1, n + 1):
            Ap = [l_m[i] * p_v[i] for i in range(m)]
            alpha = rr / sum(p_v[i] * Ap[i] for i in range(m))
            x_v = [x_v[i] + alpha * p_v[i] for i in range(m)]
            r_v = [r_v[i] - alpha * Ap[i] for i in range(m)]
            rr = sum(ri * ri for ri in r_v)
            eta_j = float(mp.sqrt(rr) / (mp.sqrt(sum(xi * xi for xi in x_v)) + mp.mpf(1)))
            eta_min = min(eta_min, eta_j)
        mp.mp.dps = old_dps

        loss_aux_h = math.log(Em / eta_min) / ((A_bump / n) ** 2)
        print(
            f"{n:3d} {p:3d} {h:9.3e} {min_nv2:8.4f} {max_nv2:8.4f} {min_nC:8.4f} {max_nC:8.4f} | "
            f"{max_mu_rat:11.4f} {one_minus_lam3:10.2e} {bR:9.2e} {max_vLvR:10.2e} {loss_aux_h:10.4f}"
        )


def audit_row_20_inequalities():
    print("\n=== AUDIT 2: row-20.md Key Inequalities on E_n(K) Optima & Rounded CG (K = 3n^2) ===")
    print(
        f"{'n':>3} {'t':>9} {'n*sqrt(t)':>9} {'lndet/(nsqrt(t))':>16} {'||De0||/Y':>10} {'sqrt(del)':>10} {'ratio_(8)':>10}"
    )
    y_prev, m_prev = None, None
    for n in [32, 64, 96]:
        K = 3.0 * n * n
        y0 = base.warm_start_y(y_prev, m_prev, n) if y_prev is not None else None
        En, yn, _, _, _ = base.solve_En(n, K, h=0.0, y0=y0, maxiter=1500)
        y_prev, m_prev = yn, n

        s, d = base.parts(yn, n)
        B_pos, J, _ = s8.build_jacobi(s, d)
        R = np.linalg.inv(J)
        e0 = np.zeros(n); e0[0] = 1.0
        y_vec = R @ e0
        Y = float(np.linalg.norm(y_vec))

        # Test t at s ~ 0, p ~ 3.5 * log2(n) -> n*sqrt(t) ~ c * p
        p_test = 4.0 * math.log2(n)
        t = min(0.5, (0.5 * p_test / n) ** 2)
        delta = 1.0 / (n * math.sqrt(t))
        D = np.linalg.inv(J + t * np.eye(n))
        sign_det, lndet = np.linalg.slogdet(np.eye(n) + 0.5 * t * R)
        assert sign_det > 0
        De0 = D @ e0
        norm_De0_Y = float(np.linalg.norm(De0)) / Y
        print(
            f"{n:3d} {t:9.3e} {n*math.sqrt(t):9.4f} {lndet/(n*math.sqrt(t)):16.4f} "
            f"{norm_De0_Y:10.4f} {math.sqrt(delta):10.4f} {norm_De0_Y/math.sqrt(delta):10.4f}"
        )


if __name__ == "__main__":
    audit_localized_20()
    audit_row_20_inequalities()
