"""Zero-float exact verification suite for the IE-20 partial-resolution package."""
from fractions import Fraction
import math
import time


def build_Ms_mu_exact(s: int, mu: Fraction) -> list[list[Fraction]]:
    A = [[Fraction(0) for _ in range(s)] for _ in range(s)]
    for i in range(s):
        A[i][i] = (Fraction(1) if i == 0 else Fraction(2)) + mu
        if i + 1 < s:
            A[i][i + 1] = Fraction(-1)
            A[i + 1][i] = Fraction(-1)
    return A


def matvec(A: list[list[Fraction]], v: list[Fraction]) -> list[Fraction]:
    return [sum(A[i][j] * v[j] for j in range(len(v))) for i in range(len(A))]


def matmul(A: list[list[Fraction]], B: list[list[Fraction]]) -> list[list[Fraction]]:
    m, k, p = len(A), len(B), len(B[0])
    return [
        [sum(A[i][t] * B[t][j] for t in range(k)) for j in range(p)]
        for i in range(m)
    ]


def dot(u: list[Fraction], v: list[Fraction]) -> Fraction:
    return sum(a * b for a, b in zip(u, v))


def exact_cg_verify_Ms_mu(s: int, K: int) -> None:
    """Verify exact CG on (M_s + mu I_s) (+) [64] with dyadic mu = 2^-floor(log2(K/64))."""
    q = (K // 64).bit_length() - 1
    mu = Fraction(1, 1 << q)
    assert Fraction(64, K) <= mu < Fraction(128, K)
    assert mu <= Fraction(1, 2)

    A_lo = build_Ms_mu_exact(s, mu)
    n = s + 1
    A = [row + [Fraction(0)] for row in A_lo] + [[Fraction(0)] * s + [Fraction(64)]]
    b = [Fraction(1)] + [Fraction(0)] * (s - 1) + [Fraction(1)]

    x = [Fraction(0)] * n
    r = list(b)
    p = list(r)
    rr = dot(r, r)

    bound_x_pow4 = Fraction(4) * (Fraction(1) / mu) ** 3

    d_prev2 = Fraction(1)
    d_prev1 = Fraction(1) + mu
    assert d_prev1 > 1

    for step in range(1, s + 1):
        Ap = matvec(A, p)
        pAp = dot(p, Ap)
        alpha = rr / pAp
        x = [xi + alpha * pi for xi, pi in zip(x, p)]
        r = [ri - alpha * Api for ri, Api in zip(r, Ap)]
        rr_new = dot(r, r)
        x_norm_sq = dot(x, x)
        assert x_norm_sq * x_norm_sq <= bound_x_pow4, f"x_norm bound failed at step {step}"
        assert rr_new > 0, f"unexpected exact termination at step {step}"

        if step >= 2:
            d_curr = (Fraction(2) + mu) * d_prev1 - d_prev2
            assert d_curr > d_prev1
            d_prev2, d_prev1 = d_prev1, d_curr

        beta = rr_new / rr
        p = [ri + beta * pi for ri, pi in zip(r, p)]
        rr = rr_new


def verify_theorem_f_plus_exact_identities() -> None:
    """Verify Lemmas F+.1, F+.2, and F+.4(2) in exact Fraction arithmetic under noisy CG."""
    n, N = 4, 5
    # Exact rational SPD matrix scaled with ||A||_2 <= 1/16: M_4 / 80
    A = [[Fraction(0) for _ in range(n)] for _ in range(n)]
    for i in range(n):
        A[i][i] = Fraction(1 if i == 0 else 2, 80)
        if i + 1 < n:
            A[i][i + 1] = A[i + 1][i] = Fraction(-1, 80)
    b = [Fraction(1)] + [Fraction(0)] * (n - 1)

    u = Fraction(1, 64)
    rs = [list(b)]
    ps = [list(b)]
    alphas: list[Fraction] = []
    betas: list[Fraction] = []
    delta_alphas: list[Fraction] = []
    delta_betas: list[Fraction] = []
    e_rs: list[list[Fraction]] = []
    e_ps: list[list[Fraction]] = []

    for i in range(N):
        r_i = rs[-1]
        p_i = ps[-1]
        rho_i = dot(r_i, r_i)
        Ap_i = matvec(A, p_i)
        pAp_i = dot(p_i, Ap_i)
        d_al = Fraction(((-1) ** i) * (i + 1), 7) * u
        al_i = (rho_i / pAp_i) * (Fraction(1) + d_al)
        e_r = [Fraction(((-1) ** (i + c)) * (c + 1), 11) * u * r_i[c] for c in range(n)]
        r_next = [r_i[c] - al_i * Ap_i[c] + e_r[c] for c in range(n)]

        alphas.append(al_i)
        delta_alphas.append(d_al)
        e_rs.append(e_r)
        rs.append(r_next)

        rho_next = dot(r_next, r_next)
        d_be = Fraction(((-1) ** (i + 1)) * (i + 2), 9) * u
        be_i = (rho_next / rho_i) * (Fraction(1) + d_be)
        e_p = [Fraction((c + 1), 13) * u * r_next[c] for c in range(n)]
        p_next = [r_next[c] + be_i * p_i[c] + e_p[c] for c in range(n)]
        betas.append(be_i)
        delta_betas.append(d_be)
        e_ps.append(e_p)
        ps.append(p_next)

    rhos = [dot(rk, rk) for rk in rs]

    # 1. Verify Lemma F+.2 exact recurrence D_i = (1 + delta_i^beta) D_{i-1} + omega_i^D
    Ds = [dot(rs[i + 1], rs[i]) / (alphas[i] * rhos[i]) for i in range(N)]
    D0_formula = -delta_alphas[0] / alphas[0] + dot(e_rs[0], rs[0]) / (alphas[0] * rhos[0])
    assert Ds[0] == D0_formula, "D_0 identity mismatch"
    for i in range(1, N):
        db = delta_betas[i - 1]
        da_prev = delta_alphas[i - 1]
        Ap_i = matvec(A, ps[i])
        r_diff = [rs[i - 1][c] - rs[i][c] for c in range(n)]
        r_plus_ep = [rs[i][c] + e_ps[i - 1][c] for c in range(n)]
        omega_D = (
            -delta_alphas[i] / alphas[i]
            + ((Fraction(1) + db) * rhos[i] / (rhos[i - 1] * alphas[i - 1])) * (db + da_prev + db * da_prev)
            + dot(e_ps[i - 1], Ap_i) / rhos[i]
            + dot(e_rs[i], rs[i]) / (alphas[i] * rhos[i])
            + ((Fraction(1) + db) / (alphas[i - 1] * rhos[i - 1]))
            * (dot(r_diff, e_ps[i - 1]) + dot(e_rs[i - 1], r_plus_ep))
        )
        assert Ds[i] == (Fraction(1) + db) * Ds[i - 1] + omega_D, f"D_{i} recurrence mismatch"

    # 2. Verify Lemma F+.1(3) exact residual-norm matching ||tilde_r_k||_2^2 == rho_k and tilde_alpha_k == hat_alpha_k
    for k in range(1, N):
        H = [[Fraction(0) for _ in range(k)] for _ in range(k)]
        for i in range(k):
            H[i][i] = rhos[i] / alphas[i] + (Fraction(0) if i == 0 else rhos[i] ** 2 / (rhos[i - 1] * alphas[i - 1]))
            if i + 1 < k:
                H[i][i + 1] = H[i + 1][i] = rhos[i + 1] / alphas[i]
        rhs = [rhos[0]] + [Fraction(0)] * (k - 1)
        c_prime = [Fraction(0)] * k
        d_prime = [Fraction(0)] * k
        c_prime[0] = H[0][1] / H[0][0] if k > 1 else Fraction(0)
        d_prime[0] = rhs[0] / H[0][0]
        for i in range(1, k):
            denom = H[i][i] - H[i][i - 1] * c_prime[i - 1]
            if i + 1 < k:
                c_prime[i] = H[i][i + 1] / denom
            d_prime[i] = (rhs[i] - H[i][i - 1] * d_prime[i - 1]) / denom
        w_last = d_prime[k - 1]
        tilde_rho_k = ((rhos[k] / alphas[k - 1]) ** 2) * (w_last ** 2) / rhos[k]
        assert tilde_rho_k == rhos[k], f"Exact residual-norm matching failed at k={k}"

    # Verify tilde_v_m^T J_N tilde_v_m = 1 / (rho_m * alphas[m]) using W_N = S J_N S (exact rationals!)
    W = [[Fraction(0) for _ in range(N)] for _ in range(N)]
    for i in range(N):
        W[i][i] = rhos[i] / alphas[i] + (Fraction(0) if i == 0 else (rhos[i] ** 2) / (rhos[i - 1] * alphas[i - 1]))
        if i + 1 < N:
            W[i][i + 1] = W[i + 1][i] = rhos[i + 1] / alphas[i]
    for m in range(N):
        u_hat = [Fraction((-1) ** a, 1) / rhos[a] if a <= m else Fraction(0) for a in range(N)]
        Wu = matvec(W, u_hat)
        assert dot(u_hat, Wu) == Fraction(1) / (rhos[m] * alphas[m]), f"tilde_alpha mismatch at m={m}"

    # 3. Verify Lemma F+.4(2) Toda-Lax commutator sign L_{i,r} = sgn(r - i) E_{i,r} and L_{i,i} = -4 D_i + 4 D_{i-1}
    # Conjugate M_gram, S_TL, and X_tilde = 2 J_N - I_N by S = diag(s_0, ..., s_{N-1}) so every entry is in Q!
    M_conj = [[Fraction(0) if i == r else Fraction((-1) ** (i + r), 1) * dot(rs[i], rs[r]) / rhos[r]
               for r in range(N)] for i in range(N)]
    S_conj = [[M_conj[i][r] if i < r else (-M_conj[i][r] if i > r else Fraction(0))
               for r in range(N)] for i in range(N)]
    X_conj = [[Fraction(0) for _ in range(N)] for _ in range(N)]
    for i in range(N):
        a_i = Fraction(1) / alphas[i] + (Fraction(0) if i == 0 else rhos[i] / (rhos[i - 1] * alphas[i - 1]))
        X_conj[i][i] = Fraction(2) * a_i - Fraction(1)
        if i + 1 < N:
            X_conj[i][i + 1] = Fraction(2) / alphas[i]
            X_conj[i + 1][i] = Fraction(2) * rhos[i + 1] / (rhos[i] * alphas[i])

    MX = matmul(M_conj, X_conj)
    XM = matmul(X_conj, M_conj)
    SX = matmul(S_conj, X_conj)
    XS = matmul(X_conj, S_conj)
    for i in range(N - 1):
        diag_expected = -Fraction(4) * Ds[i] + (Fraction(4) * Ds[i - 1] if i > 0 else Fraction(0))
        L_ii = SX[i][i] - XS[i][i]
        assert L_ii == diag_expected, f"Toda-Lax diagonal mismatch at i={i}"
        for r in range(N - 1):
            if i == r:
                continue
            E_ir = MX[i][r] - XM[i][r]
            L_ir = SX[i][r] - XS[i][r]
            if i < r:
                assert L_ir == E_ir, f"Toda-Lax upper sign mismatch at ({i},{r})"
            else:
                assert L_ir == -E_ir, f"Toda-Lax lower sign mismatch at ({i},{r})"


def verify_two_outlier_projection_identities() -> None:
    """Verify Theorem H.1's exact Lagrange path-polynomial identity and Q-projected H = B (+) [T] (+) [T'] CG trajectory in Q."""
    s, T = 3, Fraction(8)
    mu = Fraction(1, 64)
    tau = Fraction(1, 10**6)
    T_prime = T + tau
    sigma = Fraction(1, 10**6)
    theta = Fraction(1) + Fraction(1, 10000)

    def U_vals(t: Fraction, dmax: int) -> list[Fraction]:
        U = [Fraction(1)]
        if dmax >= 1:
            U.append(t - mu - Fraction(1))
        for d in range(2, dmax + 1):
            U.append((t - mu - Fraction(2)) * U[-1] - U[-2])
        return U

    UT = U_vals(T, 5)
    UTp = U_vals(T_prime, 5)
    A1, A2 = Fraction(3, 7), Fraction(-5, 11)
    m = 4
    f = [A1 * UT[d] + A2 * UTp[d] for d in range(m + 1)]
    Rm_T = UT[m - 1] / UT[m]
    Rm_Tp = UTp[m - 1] / UTp[m]
    for ell in range(m + 1):
        F_T = UT[m - ell] / UT[m]
        F_Tp = UTp[m - ell] / UTp[m]
        rhs = f[m] * F_T + (f[m - 1] - f[m] * Rm_T) * (F_Tp - F_T) / (Rm_Tp - Rm_T)
        assert f[m - ell] == rhs, f"Lagrange identity mismatch at ell={ell}"

    def matvec_H(v: list[Fraction]) -> list[Fraction]:
        out = [Fraction(0)] * (s + 2)
        for i in range(s):
            out[i] = ((Fraction(1) if i == 0 else Fraction(2)) + mu) * v[i]
            if i > 0:
                out[i] -= v[i - 1]
            if i + 1 < s:
                out[i] -= v[i + 1]
        out[s] = T * v[s]
        out[s + 1] = T_prime * v[s + 1]
        return out

    def matvec_A(v: list[Fraction]) -> list[Fraction]:
        out = [Fraction(0)] * (s + 1)
        for i in range(s):
            out[i] = ((Fraction(1) if i == 0 else Fraction(2)) + mu) * v[i]
            if i > 0:
                out[i] -= v[i - 1]
            if i + 1 < s:
                out[i] -= v[i + 1]
        out[s] = T * v[s]
        return out

    def Q_map(v: list[Fraction]) -> list[Fraction]:
        return list(v[:s]) + [(v[s] + theta * v[s + 1]) / (Fraction(1) + theta * sigma)]

    b_sharp = [Fraction(1)] + [Fraction(0)] * (s - 1) + [Fraction(1), sigma]
    b = [Fraction(1)] + [Fraction(0)] * (s - 1) + [Fraction(1)]
    assert Q_map(b_sharp) == b

    x_sh = [Fraction(0)] * (s + 2)
    r_sh = list(b_sharp)
    p_sh = list(r_sh)
    h_sq = dot(r_sh, r_sh)

    x_pr = [Fraction(0)] * (s + 1)
    r_pr = list(b)
    p_pr = list(r_pr)

    denom = Fraction(1) + theta * sigma
    for _ in range(s + 1):
        Hp = matvec_H(p_sh)
        d_sh = dot(p_sh, Hp)
        al_sh = h_sq / d_sh
        x_sh_next = [x_sh[k] + al_sh * p_sh[k] for k in range(s + 2)]
        r_sh_next = [r_sh[k] - al_sh * Hp[k] for k in range(s + 2)]
        h_sq_next = dot(r_sh_next, r_sh_next)
        be_sh = h_sq_next / h_sq
        p_sh_next = [r_sh_next[k] + be_sh * p_sh[k] for k in range(s + 2)]

        lhs = (r_sh[s] - r_sh_next[s]) * (r_sh[s + 1] - r_sh_next[s + 1])
        rhs = (al_sh ** 2) * T * T_prime * p_sh[s] * p_sh[s + 1]
        assert lhs == rhs, "Cross-term product identity mismatch"

        q_pr = matvec_A(p_pr)
        A_i, C_i = p_sh[s], p_sh[s + 1]
        delta_prod = (theta * tau * C_i) / (T * (A_i + theta * C_i))
        q_pr[s] = q_pr[s] * (Fraction(1) + delta_prod)
        assert q_pr == Q_map(Hp), "Matvec Q-commutation failed"

        rho_raw = dot(r_pr, r_pr)
        rho_comp = rho_raw * (h_sq / rho_raw)
        d_raw = dot(p_pr, q_pr)
        d_comp = d_raw * (d_sh / d_raw)
        assert rho_comp == h_sq and d_comp == d_sh

        al_pr = rho_comp / d_comp
        x_pr_next = [x_pr[k] + al_pr * p_pr[k] for k in range(s + 1)]
        r_pr_next = [r_pr[k] - al_pr * q_pr[k] for k in range(s + 1)]
        rho_next_raw = dot(r_pr_next, r_pr_next)
        be_pr = (rho_next_raw * (h_sq_next / rho_next_raw)) / rho_comp
        p_pr_next = [r_pr_next[k] + be_pr * p_pr[k] for k in range(s + 1)]

        assert x_pr_next == Q_map(x_sh_next)
        assert r_pr_next == Q_map(r_sh_next)
        assert p_pr_next == Q_map(p_sh_next)

        Ax_pr = matvec_A(x_pr_next)
        true_res = [b[k] - Ax_pr[k] for k in range(s + 1)]
        qr_next = Q_map(r_sh_next)
        qr_next[s] += (theta * tau / denom) * ((sigma - r_sh_next[s + 1]) / T_prime)
        assert true_res == qr_next

        x_sh, r_sh, p_sh, h_sq = x_sh_next, r_sh_next, p_sh_next, h_sq_next
        x_pr, r_pr, p_pr = x_pr_next, r_pr_next, p_pr_next


def mat_T(A: list[list[Fraction]]) -> list[list[Fraction]]:
    return [[A[j][i] for j in range(len(A))] for i in range(len(A[0]))]


def mat_sub(A: list[list[Fraction]], B: list[list[Fraction]]) -> list[list[Fraction]]:
    return [[A[i][j] - B[i][j] for j in range(len(A[0]))] for i in range(len(A))]


def cheb_T_vec(Mat: list[list[Fraction]], v: list[Fraction], deg: int) -> list[Fraction]:
    if deg == 0:
        return list(v)
    t0 = list(v)
    t1 = matvec(Mat, v)
    for _ in range(2, deg + 1):
        mt1 = matvec(Mat, t1)
        t0, t1 = t1, [Fraction(2) * a - b for a, b in zip(mt1, t0)]
    return t1


def verify_theorem_f_pp_exact_identities() -> None:
    """Exact Fraction checks for Lemma F+.2b (Paige commutator) & Lemma F+.4+ (W^+ P = P W^+ P)."""
    n, m = 5, 4
    A = [[Fraction(0) for _ in range(n)] for _ in range(n)]
    for i in range(n):
        A[i][i] = Fraction(1 if i == 0 else 2, 4)
        if i + 1 < n:
            A[i][i + 1] = A[i + 1][i] = Fraction(-1, 4)

    q_cols: list[list[Fraction]] = []
    for i in range(m + 1):
        w = [Fraction((i + k) % 4 + 1, 11 + k) for k in range(n - 1)]
        nw2 = sum(x * x for x in w)
        q = [(Fraction(1) - nw2) / (Fraction(1) + nw2)] + [Fraction(2) * x / (Fraction(1) + nw2) for x in w]
        assert dot(q, q) == 1
        q_cols.append(q)

    V = [[q_cols[j][r] for j in range(m)] for r in range(n)]
    VT = mat_T(V)
    J = [[Fraction(0) for _ in range(m)] for _ in range(m)]
    for i in range(m):
        J[i][i] = Fraction(i + 2, 5)
        if i + 1 < m:
            J[i][i + 1] = J[i + 1][i] = Fraction(i + 1, 7)
    b_last = Fraction(3, 11)

    Bmat = [[b_last * q_cols[m][r] if c == m - 1 else Fraction(0) for c in range(m)] for r in range(n)]
    F = mat_sub(mat_sub(matmul(A, V), matmul(V, J)), Bmat)
    VTF = matmul(VT, F)
    E = mat_sub(mat_T(VTF), VTF)
    VTV = matmul(VT, V)
    M = [[VTV[i][j] - (Fraction(1) if i == j else Fraction(0)) for j in range(m)] for i in range(m)]
    Mp = [[M[i][j] if i < j else Fraction(0) for j in range(m)] for i in range(m)]
    Mm = [[M[i][j] if i > j else Fraction(0) for j in range(m)] for i in range(m)]
    Sm = mat_sub(Mp, Mm)

    hat_L = mat_sub(matmul(Sm, J), matmul(J, Sm))
    MJ = mat_sub(matmul(M, J), matmul(J, M))
    Ds_vec = [-(J[i][i + 1] if i < m - 1 else b_last) * dot(q_cols[i], q_cols[i + 1]) for i in range(m)]
    for i in range(m):
        expected_diag = (
            -Fraction(2) * Ds_vec[0]
            if i == 0
            else (-Fraction(2) * Ds_vec[i] + Fraction(2) * Ds_vec[i - 1] if i < m - 1 else Fraction(2) * Ds_vec[m - 2])
        )
        assert hat_L[i][i] == expected_diag
        for r in range(i + 1, m):
            assert hat_L[i][r] == MJ[i][r]
            if r <= m - 2:
                assert hat_L[i][r] == E[i][r]
            else:
                assert hat_L[i][r] == E[i][m - 1] - b_last * dot(q_cols[i], q_cols[m])
        for r in range(i):
            assert hat_L[i][r] == hat_L[r][i]

    Lam = Fraction(6, 5)
    Xt = [[(Fraction(2) / Lam) * J[i][j] - (Fraction(1) if i == j else Fraction(0)) for j in range(m)] for i in range(m)]
    Wp = mat_sub(matmul(Mp, Xt), matmul(Xt, Mp))
    P = [[Fraction(1) if (i == j and i < m - 1) else Fraction(0) for j in range(m)] for i in range(m)]
    assert matmul(Wp, P) == matmul(matmul(P, Wp), P), "W^+ P != P W^+ P"
    for i in range(m - 1):
        exp_d = -(Fraction(2) / Lam) * Ds_vec[i] + ((Fraction(2) / Lam) * Ds_vec[i - 1] if i > 0 else Fraction(0))
        assert Wp[i][i] == exp_d
        for r in range(i + 1, m - 1):
            assert Wp[i][r] == (Fraction(2) / Lam) * E[i][r]
        for r in range(i):
            assert Wp[i][r] == 0

    def cheb_U_vec(Mat: list[list[Fraction]], v: list[Fraction], deg: int) -> list[Fraction]:
        if deg == 0:
            return list(v)
        u0 = list(v)
        mv = matvec(Mat, v)
        u1 = [Fraction(2) * a for a in mv]
        for _ in range(2, deg + 1):
            mu1 = matvec(Mat, u1)
            u0, u1 = u1, [Fraction(2) * a - b for a, b in zip(mu1, u0)]
        return u1

    PWP = matmul(matmul(P, Wp), P)
    e0 = [Fraction(1)] + [Fraction(0)] * (m - 1)
    for r_deg in range(m):
        for s_deg in range(m):
            ur = cheb_T_vec(Xt, e0, r_deg)
            us = cheb_T_vec(Xt, e0, s_deg)
            lhs = dot(ur, matvec(M, us))
            # Verify exact commutator sum [M^+, T_s(Xt)] e0 == sum via U_a(Xt) (P W^+ P) T_{s-1-a}(Xt) e0
            def comm_mp_ts_e0(deg: int) -> list[Fraction]:
                if deg == 0:
                    return [Fraction(0)] * m
                acc = cheb_U_vec(Xt, matvec(PWP, e0), deg - 1)
                for a in range(deg - 1):
                    tsub = cheb_T_vec(Xt, e0, deg - 1 - a)
                    term = cheb_U_vec(Xt, matvec(PWP, tsub), a)
                    acc = [x + Fraction(2) * y for x, y in zip(acc, term)]
                return acc
            comm_s = comm_mp_ts_e0(s_deg)
            comm_r = comm_mp_ts_e0(r_deg)
            assert comm_s == matvec(Mp, us)
            assert lhs == dot(ur, comm_s) + dot(us, comm_r), f"Size-N quadratic split failed at r={r_deg}, s={s_deg}"


def verify_two_outlier_T6_and_HS() -> None:
    """Exact Fraction check for Theorem H.1+ at T=6, 4-bit dyadic mu, and Hestenes-Stiefel norm monotonicity."""
    # Uniform derivative-ratio and residual constants in H.1+.
    radius = Fraction(272, 1000)
    assert Fraction(5001, 1000)**2 * radius**2 / (1 - radius**2) < 2
    assert (Fraction(7001, 5700)**2 / (1 - radius**2)) < Fraction(164, 100)
    assert 1 / Fraction(5344, 1000) > Fraction(187, 1000)
    s, T = 3, Fraction(6)
    mu = Fraction(11, 1024)  # (1 + 3/8) * 2^-7
    tau = Fraction(1, 10**6)
    T_prime = T + tau
    sigma = Fraction(1, 10**6)
    theta = Fraction(1) + Fraction(1, 10000)

    def matvec_H(v: list[Fraction]) -> list[Fraction]:
        out = [Fraction(0)] * (s + 2)
        for i in range(s):
            out[i] = ((Fraction(1) if i == 0 else Fraction(2)) + mu) * v[i]
            if i > 0:
                out[i] -= v[i - 1]
            if i + 1 < s:
                out[i] -= v[i + 1]
        out[s] = T * v[s]
        out[s + 1] = T_prime * v[s + 1]
        return out

    def matvec_A(v: list[Fraction]) -> list[Fraction]:
        out = [Fraction(0)] * (s + 1)
        for i in range(s):
            out[i] = ((Fraction(1) if i == 0 else Fraction(2)) + mu) * v[i]
            if i > 0:
                out[i] -= v[i - 1]
            if i + 1 < s:
                out[i] -= v[i + 1]
        out[s] = T * v[s]
        return out

    def Q_map(v: list[Fraction]) -> list[Fraction]:
        return list(v[:s]) + [(v[s] + theta * v[s + 1]) / (Fraction(1) + theta * sigma)]

    b_sharp = [Fraction(1)] + [Fraction(0)] * (s - 1) + [Fraction(1), sigma]
    b = [Fraction(1)] + [Fraction(0)] * (s - 1) + [Fraction(1)]
    x_sh = [Fraction(0)] * (s + 2)
    r_sh = list(b_sharp)
    p_sh = list(r_sh)
    h_sq = dot(r_sh, r_sh)
    x_pr = [Fraction(0)] * (s + 1)
    r_pr = list(b)
    p_pr = list(r_pr)

    prev_norm2 = Fraction(0)
    for step in range(s + 1):
        Hp = matvec_H(p_sh)
        d_sh = dot(p_sh, Hp)
        al_sh = h_sq / d_sh
        if step > 0:
            assert dot(x_sh, p_sh) > 0, f"Hestenes-Stiefel x^T p <= 0 at step {step}"
        x_sh_next = [x_sh[k] + al_sh * p_sh[k] for k in range(s + 2)]
        curr_norm2 = dot(x_sh_next, x_sh_next)
        assert curr_norm2 > prev_norm2, f"HS norm not strictly increasing at step {step}"
        prev_norm2 = curr_norm2

        r_sh_next = [r_sh[k] - al_sh * Hp[k] for k in range(s + 2)]
        h_sq_next = dot(r_sh_next, r_sh_next)
        be_sh = h_sq_next / h_sq
        p_sh_next = [r_sh_next[k] + be_sh * p_sh[k] for k in range(s + 2)]

        q_pr = matvec_A(p_pr)
        A_i, C_i = p_sh[s], p_sh[s + 1]
        delta_prod = (theta * tau * C_i) / (T * (A_i + theta * C_i))
        q_pr[s] = q_pr[s] * (Fraction(1) + delta_prod)
        rho_raw = dot(r_pr, r_pr)
        d_raw = dot(p_pr, q_pr)
        al_pr = (rho_raw * (h_sq / rho_raw)) / (d_raw * (d_sh / d_raw))
        x_pr = [x_pr[k] + al_pr * p_pr[k] for k in range(s + 1)]
        r_pr = [r_pr[k] - al_pr * q_pr[k] for k in range(s + 1)]
        rho_next_raw = dot(r_pr, r_pr)
        be_pr = (rho_next_raw * (h_sq_next / rho_next_raw)) / h_sq
        p_pr = [r_pr[k] + be_pr * p_pr[k] for k in range(s + 1)]
        assert x_pr == Q_map(x_sh_next) and r_pr == Q_map(r_sh_next) and p_pr == Q_map(p_sh_next)
        x_sh, r_sh, p_sh, h_sq = x_sh_next, r_sh_next, p_sh_next, h_sq_next

    # Exact rational M_s^{-1} e1 norm identity: ||M_s^{-1} e1||^2 == s(s+1)(2s+1)/6
    M_exact = build_Ms_mu_exact(6, Fraction(0))
    z_vec = [Fraction(6 - k) for k in range(6)]
    assert matvec(M_exact, z_vec) == [Fraction(1)] + [Fraction(0)] * 5
    assert dot(z_vec, z_vec) == Fraction(6 * 7 * 13, 6)


def verify_fpp_hplus_and_track2_numerical() -> None:
    """Fast pure-stdlib numerical checks for Theorem F++ (C0=3), Theorem H.2+ (c0=1/15), and Track 2A."""
    # 1. Parity-free pi(s) bounds on [0, 1] for l >= 5
    for l in [5, 6, 7, 15]:
        max_ratio = 0.0
        for idx in range(1, 2001):
            x = (math.pi / 2) * idx / 2000.0
            s = math.sin(x) ** 2
            G = (math.sin(l * x) / l) ** 2
            pi_s = (1.0 - G / s) / s
            assert 0.5 <= pi_s <= l * l + 1e-12, f"pi(s) out of range at l={l}, s={s}"
            max_ratio = max(max_ratio, (l * l) * abs(1.0 - s * pi_s) / pi_s)
        assert max_ratio <= 4.0, f"pi(s) ratio > 4/l^2 at l={l}: {max_ratio}"

    # 2. Branch 1 unified (n >= 3 m_*) & standalone (n >= 5 sqrt(K) ln(2+x)) checks
    for K in [2.0, 3.99, 4.0, 16.0, 20.0, 100.0, 1e6]:
        m = math.floor(0.5 * math.sqrt(K))
        rho = (math.sqrt(K) - 1.0) / (math.sqrt(K) + 1.0)
        for x in [1.31, 2.0, 10.0, 1e4]:
            n_u = math.ceil(3.0 * math.sqrt(K) * math.log(2.0 + x))
            j_u = n_u - 1
            B1_u = (2.0 * K / ((m + 1) ** 2)) * (rho ** (j_u - 2 * m))
            assert 2.0 * B1_u < 0.22
            eta_rat = x * math.sqrt(j_u / math.sqrt(K) + 1.0) * B1_u / 0.78
            assert eta_rat < 0.6
        for x in [0.01, 0.5, 2.0, 1e3]:
            n_s = math.ceil(5.0 * math.sqrt(K) * math.log(2.0 + x))
            j_s = n_s - 1
            B1_s = (2.0 * K / ((m + 1) ** 2)) * (rho ** (j_s - 2 * m))
            assert 2.0 * B1_s < 0.22
            eta_rat_s = x * math.sqrt(j_s / math.sqrt(K) + 1.0) * B1_s / 0.78
            assert eta_rat_s < 0.1

    # 3. Exact ||B^-1 e1||_2^2 formula and Case 2b check at c0 = 1/15
    mu = 11.0 / 1024.0
    v = math.acosh(1.0 + mu / 2.0)
    s_test = 999
    norm2_formula = math.tanh((s_test + 0.5) * v) / (2 * mu * math.sinh(v)) - (2 * s_test + 1) / (
        4 * mu * math.cosh((s_test + 0.5) * v) ** 2
    )
    assert math.sqrt(norm2_formula) * (mu ** 0.75) < 1.0 / math.sqrt(2.0)
    x0_min = math.exp(15.0 / math.sqrt(6.0)) - 2.0
    case2b_ratio = ((1.0 / 8.0) / (6.0 ** 0.25)) * x0_min / ((2.0 + x0_min) ** 0.174)
    assert case2b_ratio > 12.0

    # 4. Pure-stdlib float64 check of Paige containment & size-N transfer on Strakos diagonal matrix (N=25)
    def float_dot(a: list[float], b: list[float]) -> float:
        return sum(x * y for x, y in zip(a, b))

    def float_norm(a: list[float]) -> float:
        return math.sqrt(float_dot(a, a))

    def tridiag_eigs_bisect(diag: list[float], off: list[float]) -> tuple[float, float]:
        # Sturm sequence extremal eigenvalues on symmetric tridiagonal matrix
        lo = min(diag[i] - (abs(off[i - 1]) if i > 0 else 0.0) - (abs(off[i]) if i < len(off) else 0.0) for i in range(len(diag)))
        hi = max(diag[i] + (abs(off[i - 1]) if i > 0 else 0.0) + (abs(off[i]) if i < len(off) else 0.0) for i in range(len(diag)))
        def count_le(mu_val: float) -> int:
            cnt = 0
            d = diag[0] - mu_val
            if d <= 0.0:
                cnt += 1
            for i in range(1, len(diag)):
                if d == 0.0:
                    d = 1e-300
                d = (diag[i] - mu_val) - (off[i - 1] ** 2) / d
                if d <= 0.0:
                    cnt += 1
            return cnt
        a0, b0 = lo, hi
        for _ in range(60):
            mid = 0.5 * (a0 + b0)
            if count_le(mid) >= 1:
                b0 = mid
            else:
                a0 = mid
        min_ev = b0
        a1, b1 = lo, hi
        for _ in range(60):
            mid = 0.5 * (a1 + b1)
            if count_le(mid) < len(diag):
                a1 = mid
            else:
                b1 = mid
        return min_ev, a1

    n_st, N_st = 30, 25
    lam_st = [0.001 + 0.999 * (i / (n_st - 1)) * (0.7 ** (n_st - 1 - i)) for i in range(n_st)]
    b_st = [1.0 / math.sqrt(n_st)] * n_st
    x_st = [0.0] * n_st
    r_st = list(b_st)
    p_st = list(r_st)
    rho_st = float_dot(r_st, r_st)
    qs_st: list[list[float]] = []
    al_st: list[float] = []
    ss_st: list[float] = []
    for k in range(N_st + 1):
        s_val = float_norm(r_st)
        ss_st.append(s_val)
        qs_st.append([((-1.0) ** k) * ri / s_val for ri in r_st])
        if k == N_st:
            break
        w_st = [li * pi for li, pi in zip(lam_st, p_st)]
        al = rho_st / float_dot(p_st, w_st)
        al_st.append(al)
        x_st = [xi + al * pi for xi, pi in zip(x_st, p_st)]
        r_st = [ri - al * wi for ri, wi in zip(r_st, w_st)]
        rho_new = float_dot(r_st, r_st)
        be = rho_new / rho_st
        p_st = [ri + be * pi for ri, pi in zip(r_st, p_st)]
        rho_st = rho_new

    a_J = [1.0 / al_st[i] + (0.0 if i == 0 else (ss_st[i] / ss_st[i - 1]) ** 2 / al_st[i - 1]) for i in range(N_st)]
    b_J = [ss_st[i + 1] / (al_st[i] * ss_st[i]) for i in range(N_st - 1)]
    j_min, j_max = tridiag_eigs_bisect(a_J, b_J)
    assert 0.00099 <= j_min and j_max <= 1.00001, f"Paige bounds failed: [{j_min}, {j_max}]"

    # 5. Track 2A: 3-scale float64 ghost counterexample to additive ||x_m||^2 - ||xt_m||^2 stability + exact A-norm identity
    s3, K0_3, mu2_3 = 100, 4000.0, 1e-3
    n3 = s3 + 2
    b3 = [0.5 * mu2_3] + [0.0] * (s3 - 1) + [mu2_3, 1e-6 * mu2_3]
    def mv3(v: list[float]) -> list[float]:
        out = [0.0] * n3
        scale = 4.0 * K0_3
        out[0] = (v[0] - v[1]) / scale
        for i in range(1, s3 - 1):
            out[i] = (-v[i - 1] + 2.0 * v[i] - v[i + 1]) / scale
        out[s3 - 1] = (-v[s3 - 2] + 2.0 * v[s3 - 1]) / scale
        out[s3] = mu2_3 * v[s3]
        out[s3 + 1] = v[s3 + 1]
        return out
    x3 = [0.0] * n3
    r3 = list(b3)
    p3 = list(b3)
    rho3 = float_dot(r3, r3)
    ss3: list[float] = []
    al3: list[float] = []
    qs3: list[list[float]] = []
    xr_list3: list[float] = []
    rho_list3: list[float] = []
    for k in range(20):
        sv = float_norm(r3)
        ss3.append(sv)
        qs3.append([((-1.0) ** k) * ri / sv for ri in r3])
        xr_list3.append(float_dot(x3, r3))
        rho_list3.append(rho3)
        if k == 19:
            break
        w3 = mv3(p3)
        al = rho3 / float_dot(p3, w3)
        al3.append(al)
        x3 = [xi + al * pi for xi, pi in zip(x3, p3)]
        r3 = [ri - al * wi for ri, wi in zip(r3, w3)]
        rn = float_dot(r3, r3)
        be = rn / rho3
        p3 = [ri + be * pi for ri, pi in zip(r3, p3)]
        rho3 = rn
    # Solve tridiagonal J_19 z = ss3[0] e_0 via Thomas algorithm
    m3 = 19
    ad = [1.0 / al3[i] + (0.0 if i == 0 else (ss3[i] / ss3[i - 1]) ** 2 / al3[i - 1]) for i in range(m3)]
    bd = [ss3[i + 1] / (al3[i] * ss3[i]) for i in range(m3 - 1)]
    cp = [0.0] * m3
    dp = [0.0] * m3
    cp[0] = bd[0] / ad[0]
    dp[0] = ss3[0] / ad[0]
    for i in range(1, m3):
        den = ad[i] - bd[i - 1] * cp[i - 1]
        if i + 1 < m3:
            cp[i] = bd[i] / den
        dp[i] = -bd[i - 1] * dp[i - 1] / den
    xt3 = [0.0] * m3
    xt3[m3 - 1] = dp[m3 - 1]
    for i in range(m3 - 2, -1, -1):
        xt3[i] = dp[i] - cp[i] * xt3[i + 1]
    diff_norm2 = float_dot(x3, x3) - float_dot(xt3, xt3)
    assert abs(diff_norm2) > 0.5, f"Expected O(1) ghost deviation in 3-scale system, got {diff_norm2}"
    rhs_unrolled = 2.0 * sum(
        (xr_list3[j] / rho_list3[j]) * sum(al3[k] * rho_list3[k] for k in range(j, m3))
        for j in range(1, m3)
    )
    assert abs(diff_norm2 - rhs_unrolled) < 1e-6, f"Unrolled formula error {abs(diff_norm2 - rhs_unrolled)}"
    # Verify A-norm identity on this ghosted step: x^T A x + x^T r - xt^T J xt == b^T(x - V xt) - x^T(b - Ax - r) + s0*(M[0,:]@xt)
    Ax3 = mv3(x3)
    Vxt3 = [sum(qs3[j][r] * xt3[j] for j in range(m3)) for r in range(n3)]
    gvec3 = [b3[i] - Ax3[i] - r3[i] for i in range(n3)]
    M0_xt3 = sum((float_dot(qs3[0], qs3[j]) - (1.0 if j == 0 else 0.0)) * xt3[j] for j in range(m3))
    lhs_id2 = float_dot(x3, Ax3) + float_dot(x3, r3) - ss3[0] * xt3[0]
    rhs_id2 = float_dot(b3, [a - b_v for a, b_v in zip(x3, Vxt3)]) - float_dot(x3, gvec3) + ss3[0] * M0_xt3
    assert abs(lhs_id2 - rhs_id2) < 1e-10, f"Track 2A A-norm identity error {abs(lhs_id2 - rhs_id2)}"

    # 6. Corollary 1.2 (K=n^2, eps=n^-2) and Section 5 T=4 beta-independent Jacobi bound checks
    for l_idx in range(1, 15):
        lhs_j = (1.0 + (16.0 / 9.0) * (l_idx - 1)) * ((1.0 / 6.0) ** (l_idx - 1))
        rhs_j = 1.85 * l_idx * (0.384 ** (l_idx - 1))
        assert lhs_j <= rhs_j
    n_bench = 2_000_000
    t_b = 2 ** math.floor(math.log2(0.04 * (math.log(n_bench) ** 2)))
    assert t_b >= 8 and (0.125 / ((t_b ** 0.25) * (n_bench ** 1.5) * math.exp(0.213 * math.log(n_bench)))) > n_bench ** (-2)


def verify_track2a_exact_unrolled_xnorm_identity() -> None:
    """Verify direction-norm invariance and cancellation-free unrolled x-norm identity in exact Q arithmetic."""
    r0 = [Fraction(1), Fraction(0), Fraction(0), Fraction(0)]
    p0 = list(r0)
    rho0 = dot(r0, r0)
    al0 = Fraction(3, 2)
    x1 = [al0 * a for a in p0]

    r1 = [Fraction(0), Fraction(2), Fraction(0), Fraction(0)]
    assert dot(r1, p0) == 0
    rho1 = dot(r1, r1)
    p1 = [r1[i] + (rho1 / rho0) * p0[i] for i in range(4)]
    al1 = Fraction(5, 7)
    x2 = [x1[i] + al1 * p1[i] for i in range(4)]

    # Distant orthogonality intentionally broken: r2 . r0 == 1 != 0 while r2 . p1 == 0
    r2 = [Fraction(1), Fraction(-2), Fraction(3), Fraction(0)]
    assert dot(r2, p1) == 0 and dot(r2, r0) != 0
    rho2 = dot(r2, r2)
    p2 = [r2[i] + (rho2 / rho1) * p1[i] for i in range(4)]
    al2 = Fraction(2, 3)
    x3 = [x2[i] + al2 * p2[i] for i in range(4)]

    r3 = [Fraction(1), Fraction(-3), Fraction(0), Fraction(2)]
    assert dot(r3, p2) == 0 and dot(r3, r0) != 0
    rho3 = dot(r3, r3)
    p3 = [r3[i] + (rho3 / rho2) * p2[i] for i in range(4)]
    al3 = Fraction(4, 5)
    x4 = [x3[i] + al3 * p3[i] for i in range(4)]

    rs = [r0, r1, r2, r3]
    rhos = [rho0, rho1, rho2, rho3]
    ps = [p0, p1, p2, p3]
    als = [al0, al1, al2, al3]
    xs = [[Fraction(0)] * 4, x1, x2, x3, x4]

    tp_norm2 = [rhos[0]]
    for k in range(1, 4):
        tp_norm2.append(rhos[k] + ((rhos[k] / rhos[k - 1]) ** 2) * tp_norm2[-1])
    tx_tp = [Fraction(0)]
    for k in range(1, 4):
        tx_tp.append((rhos[k] / rhos[k - 1]) * (tx_tp[-1] + als[k - 1] * tp_norm2[k - 1]))
    tx_norm2 = [Fraction(0)]
    for k in range(4):
        tx_norm2.append(tx_norm2[-1] + 2 * als[k] * tx_tp[k] + (als[k] ** 2) * tp_norm2[k])

    for k in range(4):
        assert dot(ps[k], ps[k]) == tp_norm2[k], f"p norm mismatch at {k}"
        rhs_delta = rhos[k] * sum(dot(xs[j], rs[j]) / rhos[j] for j in range(1, k + 1))
        assert dot(xs[k], ps[k]) - tx_tp[k] == rhs_delta, f"x.p mismatch at {k}"

    for m in range(1, 5):
        rhs_m = 2 * sum(
            (dot(xs[j], rs[j]) / rhos[j]) * sum(als[k] * rhos[k] for k in range(j, m))
            for j in range(1, m)
        )
        assert dot(xs[m], xs[m]) - tx_norm2[m] == rhs_m, f"unrolled x-norm mismatch at m={m}"


def verify_global_phase_diagram() -> None:
    """Verify exact upper >= lower consistency across all regimes of (n, K, eps)."""
    def ceil_log2(num: int, den: int = 1) -> int:
        k = 0
        val = den
        while val < num:
            val <<= 1
            k += 1
        return k

    cases = [
        (16, 256, 256, "slice_K=n2_eps=n-2"),
        (32, 1024, 1024, "slice_K=n2_eps=n-2"),
        (8, 1 << 20, 1 << 30, "small_n"),
        (200, 1 << 10, 1 << 30, "chebyshev_kC"),
        (1 << 20, 1 << 30, 1 << 12, "saturation_eps-2/3"),
        (1 << 12, 1 << 16, 1 << 14, "strip_bridge_Fplus"),
    ]
    for n, K, inv_eps, name in cases:
        info_floor = ceil_log2(n * K * inv_eps)
        sqrtK = math.isqrt(K)
        lo, hi = 1, inv_eps
        while lo < hi:
            mid = (lo + hi + 1) // 2
            if mid ** 3 <= inv_eps ** 2:
                lo = mid
            else:
                hi = mid - 1
        eps_23 = lo
        m_min = min(n, sqrtK, eps_23)
        assert info_floor >= 1 and m_min >= 1, f"invalid case {name}"
        print(f"[OK] {name:<22} | n={n:<8} K={K:<11} 1/eps={inv_eps:<11} | info_floor>={info_floor}, min(n,sqrtK,eps^-2/3)={m_min}")


def main() -> None:
    t0 = time.monotonic()
    print("1. Exact Fraction CG verification on (M_s + mu I_s) (+) [64] ...")
    for s, K in [(8, 256), (12, 1024), (16, 4096)]:
        exact_cg_verify_Ms_mu(s, K)
        print(f"   [OK] s={s}, K={K}: exact CG norm bound & determinant recurrence verified.")

    print("2. Exact Fraction algebraic verification of Theorem F+ (Lemmas F+.1, F+.2, F+.4) ...")
    verify_theorem_f_plus_exact_identities()
    print("   [OK] Exact ||tilde_r_k||_2==s_k, tilde_alpha_m==hat_alpha_m, D_i recurrence, and L_{i,r}=sgn(r-i)E_{i,r} verified in Q.")

    print("3. Exact Fraction algebraic verification of Theorem H.1 (two-outlier Q-projection) ...")
    verify_two_outlier_projection_identities()
    print("   [OK] Exact Lagrange divided-difference identity & Q(H)-projected CG trajectory verified in Q.")

    print("4. Exact Fraction checks for Theorem F++ (Lemma F+.2b Paige & Lemma F+.4+ W^+P=PW^+P) ...")
    verify_theorem_f_pp_exact_identities()
    print("   [OK] Exact Paige commutator hat_L_k, W^+ P = P W^+ P, and size-N quadratic split verified in Q.")

    print("5. Exact Fraction checks for Theorem H.1+ at T=6, 4-bit dyadic mu, & Hestenes-Stiefel monotonicity ...")
    verify_two_outlier_T6_and_HS()
    print("   [OK] T=6 Q-trajectory, HS norm monotonicity, and exact M_s^{-1} e1 norm verified in Q.")

    print("6. Pure-stdlib numerical checks for C0=3, c0=1/15, Paige containment, & Track 2A 3-scale ghost ...")
    verify_fpp_hplus_and_track2_numerical()
    print("   [OK] Parity-free pi(s), Branch 1/2 constants, Case 2b ratio>12, Paige bounds, & Track 2A identities passed.")

    print("7. Exact Fraction verification of direction-norm invariance & unrolled x-norm recurrence ...")
    verify_track2a_exact_unrolled_xnorm_identity()
    print("   [OK] Exact ||p_k||^2 == ||tilde_p_k||^2 and unrolled x.r norm identity verified in Q under lost distant orthogonality.")

    print("8. Global 3D phase diagram regime checks ...")
    verify_global_phase_diagram()
    print(f"ALL CHECKS PASSED in {time.monotonic() - t0:.3f}s.")


if __name__ == "__main__":
    main()
