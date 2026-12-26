"""Live p-bit Rounded CG Verification of row-20.md Inequalities (Eqs. 2, 4, 6, 7, 8).
Author: Nima Sahraneshinsamani
"""
import math
import sys
import numpy as np

sys.path.insert(0, "/home/nima/Downloads/work_on_open_problems_v1/IE-20-cg-precision/code")
import tp_diagnostics_and_witness as base


def rn_p(x, p):
    """Round scalar float x to p significand bits (unbounded exponent)."""
    if x == 0.0:
        return 0.0
    m, e = math.frexp(x)
    # m in [0.5, 1) or (-1, -0.5]; scale by 2^p
    q = round(m * (1 << p))
    return math.ldexp(q, e - p)


def rn_vec(v, p):
    return np.array([rn_p(float(x), p) for x in v], dtype=np.float64)


def rn_dot(a, b, p):
    """Left-to-right p-bit rounded dot product with separate mul and add."""
    acc = 0.0
    for i in range(len(a)):
        prod = rn_p(float(a[i]) * float(b[i]), p)
        acc = rn_p(acc + prod, p)
    return acc


def rn_matvec(A, v, p):
    n = A.shape[0]
    out = np.zeros(n, dtype=np.float64)
    for i in range(n):
        out[i] = rn_dot(A[i], v, p)
    return out


def rounded_cg_run(A, b, n_steps, p):
    """Run p-bit Hestenes-Stiefel CG and return V_r, J_c, true_eta, s_norms."""
    N = len(b)
    A_r = np.array([[rn_p(float(A[i, j]), p) for j in range(N)] for i in range(N)], dtype=np.float64)
    b_r = rn_vec(b, p)
    norm_A = float(np.linalg.norm(A_r, 2))
    norm_b = float(np.linalg.norm(b_r, 2))

    x = np.zeros(N, dtype=np.float64)
    r = b_r.copy()
    p_dir = r.copy()
    V_cols = []
    alphas = []
    betas = []
    s_norms = []
    x_norms = []
    true_etas = []

    rr = rn_dot(r, r, p)
    for j in range(n_steps):
        s_j = math.sqrt(max(rr, 1e-300))
        s_norms.append(s_j)
        V_cols.append(r / float(np.linalg.norm(r, 2)))
        true_res = float(np.linalg.norm(b_r - A_r @ x, 2))
        nx = float(np.linalg.norm(x, 2))
        x_norms.append(nx)
        true_etas.append(true_res / (norm_A * nx + norm_b))

        Ap = rn_matvec(A_r, p_dir, p)
        pAp = rn_dot(p_dir, Ap, p)
        if pAp <= 0.0:
            break
        alpha = rn_p(rr / pAp, p)
        alphas.append(alpha)

        # x = x + alpha * p_dir; r = r - alpha * Ap
        x = np.array([rn_p(float(x[i]) + rn_p(alpha * float(p_dir[i]), p), p) for i in range(N)])
        r = np.array([rn_p(float(r[i]) - rn_p(alpha * float(Ap[i]), p), p) for i in range(N)])
        rr_new = rn_dot(r, r, p)
        if rr_new <= 0.0:
            betas.append(0.0)
            break
        beta = rn_p(rr_new / rr, p)
        betas.append(beta)
        p_dir = np.array([rn_p(float(r[i]) + rn_p(beta * float(p_dir[i]), p), p) for i in range(N)])
        rr = rr_new

    m = len(V_cols)
    V_r = np.column_stack(V_cols)
    J_c = np.zeros((m, m), dtype=np.float64)
    for j in range(m):
        J_c[j, j] = 1.0 / alphas[j] + (betas[j - 1] / alphas[j - 1] if j > 0 else 0.0)
        if j < m - 1:
            off = -math.sqrt(betas[j]) / alphas[j]
            J_c[j, j + 1] = off
            J_c[j + 1, j] = off
    return V_r, J_c, np.array(true_etas), np.array(s_norms), np.array(x_norms)


def main():
    print("=== LIVE p-BIT ROUNDED CG AUDIT OF row-20.md (K = 3n^2, Rotated E_n(K) Optima) ===")
    print(
        f"{'n':>3} {'p':>3} {'min_eta/En':>10} {'||tril(R2U)||/||R2U||':>21} "
        f"{'eq6_lndet':>10} {'eq7_rat':>10} {'eq8_rat':>10} {'max_w_dd':>10}"
    )
    rng = np.random.default_rng(42)
    y_prev, n_prev = None, None
    for n in [32, 64]:
        K = 3.0 * n * n
        y0 = base.warm_start_y(y_prev, n_prev, n) if y_prev is not None else None
        En, yn, _, _, _ = base.solve_En(n, K, h=0.0, y0=y0, maxiter=1500)
        y_prev, n_prev = yn, n

        lam, nu = base.chain_to_measure_eigh(*base.parts(yn, n))
        # Orthogonal rotation to couple all coordinates in p-bit rounding
        Q, _ = np.linalg.qr(rng.standard_normal((n, n)))
        A = (Q * lam[None, :]) @ Q.T
        A = 0.5 * (A + A.T)
        b = Q @ np.sqrt(nu)

        L_bits = math.log2(n * K / En)
        for mult in [3, 4, 5]:
            p = int(math.ceil(mult * math.log2(n)))
            V_r, J_c, true_etas, s_norms, x_norms = rounded_cg_run(A, b, n, p)
            m = V_r.shape[1]
            G_r = V_r.T @ V_r
            U = np.triu(G_r, 1)

            B = float(np.linalg.norm(J_c, 2))
            J = J_c / B
            R = np.linalg.inv(J)
            R2U = (R @ R) @ U
            tril_R2U = np.tril(R2U)
            tril_rat = float(np.linalg.norm(tril_R2U, "fro") / max(1e-30, np.linalg.norm(R2U, "fro")))

            e0 = np.zeros(m); e0[0] = 1.0
            y_vecs = [R @ (e0 - s_norms[j] * np.eye(m)[j]) for j in range(m)]
            Y_c = np.array([float(np.linalg.norm(yv)) * B for yv in y_vecs])
            # Wait: J_c^{-1} = R / B, so Y_j^c = ||R(e_0 - s_j e_j)|| / B? Let's check units:
            # J_c * x_j^c = e_0 - s_j e_j => y_j^c = J_c^{-1}(e_0 - s_j e_j) = (R / B)(e_0 - s_j e_j)
            Y_c = np.array([float(np.linalg.norm(yv)) / B for yv in y_vecs])
            dd = np.maximum(0.0, Y_c - x_norms) / s_norms
            max_w_dd = float(np.max(En * dd))

            Y = float(np.linalg.norm(R @ e0))
            t = min(0.5, (0.5 * p / n) ** 2)
            T_scale = n / math.sqrt(t)
            D = np.linalg.inv(J + t * np.eye(m))
            _, lndet = np.linalg.slogdet(np.eye(m) + 0.5 * t * R)
            eq6 = float(lndet / (n * math.sqrt(t)))

            De0 = D @ e0
            lhs_7 = float(np.linalg.norm(U.T @ (R @ (R @ e0))))
            rhs_7 = (math.log(n) ** 2) * math.sqrt(T_scale / t) * float(np.linalg.norm(De0))
            eq7_rat = lhs_7 / max(1e-30, rhs_7)

            delta = 1.0 / (n * math.sqrt(t))
            eq8_rat = (float(np.linalg.norm(De0)) / Y) / math.sqrt(delta)

            print(
                f"{n:3d} {p:3d} {float(np.min(true_etas))/En:10.5f} {tril_rat:21.4e} "
                f"{eq6:10.4f} {eq7_rat:10.4f} {eq8_rat:10.4f} {max_w_dd:10.4e}"
            )


if __name__ == "__main__":
    main()
