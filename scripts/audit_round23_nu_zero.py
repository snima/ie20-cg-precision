"""Numerical Stress Test of Round 23 nu -> 0 Proofs (relative-23.md & filter-23.md).
Author: Nima Sahraneshinsamani
"""
import math
import sys
import numpy as np

sys.path.insert(0, "/home/nima/Downloads/work_on_open_problems_v1/IE-20-cg-precision/code")
import tp_diagnostics_and_witness as base
import tp_w2star_repaired_and_jn as s8
import audit_row20_live_rounded_cg as rcg


def audit_relative_23():
    print("=== AUDIT 1: relative-23.md (K/n^2 -> inf: K = n^2 ln n, K = n^3, K = n^4) ===")
    print(
        f"{'regime':>9} {'n':>3} {'n*min_Li':>9} {'n*max_Li':>9} {'max_nuz2':>9} | "
        f"{'Y0/n^.8':>8} {'n^.8*P0':>8} {'tail_act':>8} {'sum_dH/L':>9}"
    )
    J_cut = 4
    for reg_name, K_fn in [
        ("n^2*ln n", lambda n: (n * n) * math.log(n)),
        ("n^3", lambda n: float(n ** 3)),
        ("n^4", lambda n: float(n ** 4)),
    ]:
        y_prev, m_prev = None, None
        for n in [32, 64, 96]:
            m = n + 1
            K = K_fn(n)
            y0 = base.warm_start_y(y_prev, m_prev, m) if y_prev is not None else None
            Em, y, _, _, _ = base.solve_En(m, K, h=0.0, y0=y0, maxiter=1500)
            y_prev, m_prev = y, m

            s, d = base.parts(y, m)
            u = 1.0 / (s ** 2)
            V = float(np.sum(u))
            w, alpha, beta, res_kkt, _ = s8.recover_kkt_duals(y, m, K)
            B_pos, J, _ = s8.build_jacobi(s, d)
            evals, evecs = np.linalg.eigh(B_pos)
            p = evecs[:, -1]
            if p[0] < 0:
                p = -p

            z_vec = math.sqrt(2.0 * alpha) * s * p
            a_vec = math.sqrt(2.0 * alpha) * np.array([
                (s[i] * p[i] + (s[i + 1] * p[i + 1] if i + 1 < m else 0.0)) / d[i]
                for i in range(m)
            ])
            L_vec = np.array([a_vec[i - 1] * z_vec[i] for i in range(1, m)])  # L_1 .. L_{m-1}
            uz2 = u * (z_vec ** 2)

            # Active tail fraction (i in [m//2, m - J_cut] with n * w_i >= 0.1)
            # Note w has indices 0..m-2 corresponding to j = 1..m-1
            tail_w = w[m // 2 - 1:m - 1 - J_cut]
            tail_act = float(np.mean(n * tail_w >= 0.1))

            # Compute X_j, P_0^* = (T_{0,j_int}/X_{j_int})^2 at middle active j_int
            j_int = int(0.6 * m)
            T_0j = float(np.sum(d[:j_int]))
            X_j = math.sqrt(sum(u[i] * (float(np.sum(d[i:j_int])) ** 2) for i in range(j_int)))
            P0_star = (T_0j / X_j) ** 2
            Y0_prime = (n * n) / math.sqrt(V)

            # Compute H_i = a_{i-1}^2 / u_i + u_i * F_i / 4 for 1 <= i <= m - J_cut
            # Using F_i = z_i^2 - w_i / u_i (exact from kkt2)
            F_vec = np.maximum(0.0, z_vec[1:] ** 2 - w / u[1:])
            H_vec = np.array([a_vec[i - 1] ** 2 / u[i] + 0.25 * u[i] * F_vec[i - 1] for i in range(1, m - J_cut)])
            sum_dH_L = float(np.sum(np.abs(np.diff(H_vec)) / L_vec[:len(H_vec) - 1]))

            L_sub = L_vec[:m - 1 - J_cut]
            print(
                f"{reg_name:>9} {n:3d} {n*float(np.min(L_sub)):9.4f} {n*float(np.max(L_sub)):9.4f} "
                f"{n*float(np.max(uz2)):9.4f} | {Y0_prime/(n**0.8):8.3f} {(n**0.8)*P0_star:8.4f} "
                f"{tail_act:8.3f} {sum_dH_L:9.4f}"
            )


def audit_filter_23_live():
    print("\n=== AUDIT 2: filter-23.md (No (ln n)^2 Factor) on Live p-bit Rounded CG (K = n^3) ===")
    print(
        f"{'n':>3} {'p':>3} {'min_eta/En':>10} {'filter23_rat':>13} {'corner_t*F':>12} {'exp(-cm*sqt)':>13}"
    )
    rng = np.random.default_rng(123)
    y_prev, n_prev = None, None
    for n in [32, 64]:
        K = float(n ** 3)
        y0 = base.warm_start_y(y_prev, n_prev, n) if y_prev is not None else None
        En, yn, _, _, _ = base.solve_En(n, K, h=0.0, y0=y0, maxiter=1500)
        y_prev, n_prev = yn, n

        lam, nu = base.chain_to_measure_eigh(*base.parts(yn, n))
        Q, _ = np.linalg.qr(rng.standard_normal((n, n)))
        A = (Q * lam[None, :]) @ Q.T
        A = 0.5 * (A + A.T)
        b = Q @ np.sqrt(nu)

        for mult in [4, 5]:
            p = int(math.ceil(mult * math.log2(n)))
            V_r, J_c, true_etas, s_norms, x_norms = rcg.rounded_cg_run(A, b, n, p)
            m = V_r.shape[1]
            G_r = V_r.T @ V_r
            U = np.triu(G_r, 1)
            B = float(np.linalg.norm(J_c, 2))
            J = J_c / B
            R = np.linalg.inv(J)

            t = min(0.5, (0.5 * p / n) ** 2)
            T_scale = n / math.sqrt(t)
            D = np.linalg.inv(J + t * np.eye(m))
            e0 = np.zeros(m); e0[0] = 1.0
            em = np.zeros(m); em[-1] = 1.0

            lhs_f23 = float(np.linalg.norm(U.T @ (R @ (R @ e0))))
            rhs_f23 = math.sqrt(T_scale / t) * float(np.linalg.norm(D @ e0))
            f23_rat = lhs_f23 / max(1e-30, rhs_f23)

            corner = float(em @ np.linalg.solve(J + 0.5 * t * np.eye(m), e0))
            cheb_bound = math.exp(-0.5 * m * math.sqrt(t))
            print(
                f"{n:3d} {p:3d} {float(np.min(true_etas))/En:10.5f} {f23_rat:13.5f} "
                f"{t*abs(corner):12.3e} {cheb_bound:13.3e}"
            )


if __name__ == "__main__":
    audit_relative_23()
    audit_filter_23_live()
