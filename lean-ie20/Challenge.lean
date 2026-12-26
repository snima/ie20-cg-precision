import Mathlib

/-!
# IE-20 Core Algebraic & Spectral Engines (`Challenge.lean`)

Author: Nima Sahraneshinsamani
Companion Lean 4 formalization of the core algebraic and spectral lemmas in
*Ghostbusters of the Krylov Cliff: Closing the Precision Phase Transition of
Conjugate Gradients (IE-20)* (Zenodo DOI: 10.5281/zenodo.25657909).

This file is the minimal trusted statement boundary and imports ONLY `Mathlib`.
-/

namespace IE20

/-- The Binomial-Sieve passband polynomial
`F_r(x) = ∑_{j = ⌈r/4⌉}^r C(r, j) x^j (1 - x)^(r - j)`. -/
def binomialSieve (r : ℕ) (x : ℝ) : ℝ :=
  ∑ j ∈ Finset.Icc ((r + 3) / 4) r,
    (Nat.choose r j : ℝ) * x ^ j * (1 - x) ^ (r - j)

/-- Action of a symmetric tridiagonal matrix with diagonal `a` and off-diagonal `b`
(coupling index `i` to `i + 1`) on a vector `u : Fin m → ℝ`. -/
def tridiagApply {m : ℕ} (a b u : Fin m → ℝ) (i : Fin m) : ℝ :=
  a i * u i
  + (if h : i.val + 1 < m then b i * u ⟨i.val + 1, h⟩ else 0)
  + (if h : 0 < i.val then b ⟨i.val - 1, by omega⟩ * u ⟨i.val - 1, by omega⟩ else 0)

/-- Conductance weight `C_i = b_i * p_i * p_{i+1}` on edge `(i, i + 1)`
(defined as `0` at the right boundary `i = m - 1`). -/
def edgeConductance {m : ℕ} (b p : Fin m → ℝ) (i : Fin m) : ℝ :=
  if h : i.val + 1 < m then b i * p i * p ⟨i.val + 1, h⟩ else 0

/-- Theorem 1a (Binomial-Sieve passband defect, exact fourth-power form):
For every `r : ℕ` and `x ∈ [1/2, 1]`,
`0 ≤ 1 - F_r(x)` and `(1 - F_r(x))^4 ≤ (81 / 128)^r`. -/
def BinomialSieveDefectPow4Stmt : Prop :=
  ∀ (r : ℕ) (x : ℝ), (1 / 2 : ℝ) ≤ x → x ≤ 1 →
    0 ≤ 1 - binomialSieve r x ∧
    (1 - binomialSieve r x) ^ 4 ≤ (81 / 128 : ℝ) ^ r

/-- Theorem 1b (Binomial-Sieve passband defect, real-exponent form):
For every `r : ℕ` and `x ∈ [1/2, 1]`,
`1 - F_r(x) ≤ 2^(r / 4) * (1 - x / 2)^r`. -/
def BinomialSieveDefectRpowStmt : Prop :=
  ∀ (r : ℕ) (x : ℝ), (1 / 2 : ℝ) ≤ x → x ≤ 1 →
    1 - binomialSieve r x ≤ (2 : ℝ) ^ ((r : ℝ) / 4) * (1 - x / 2) ^ r

/-- Theorem 1c (Binomial-Sieve ℓ¹ coefficient bound):
For every `r : ℕ`,
`∑_{j = ⌈r/4⌉}^r C(r, j) * 2^j ≤ 3^r`. -/
def BinomialSieveL1BoundStmt : Prop :=
  ∀ (r : ℕ),
    ∑ j ∈ Finset.Icc ((r + 3) / 4) r, (Nat.choose r j : ℝ) * (2 : ℝ) ^ j ≤ (3 : ℝ) ^ r

/-- Theorem 2a (Ground-state Doob Dirichlet form identity):
If `B p = λ₁ p`, then for any `η : Fin m → ℝ`,
`∑_i η_i p_i ((λ₁ I - B)(η p))_i = ∑_{i : i + 1 < m} C_i (η_{i+1} - η_i)^2`. -/
def DoobDirichletIdentityStmt : Prop :=
  ∀ {m : ℕ} (a b p η : Fin m → ℝ) (lam1 : ℝ),
    (∀ i, tridiagApply a b p i = lam1 * p i) →
    ∑ i : Fin m, η i * p i * (lam1 * (η i * p i) - tridiagApply a b (fun k => η k * p k) i) =
    ∑ i : Fin m,
      if h : i.val + 1 < m then
        edgeConductance b p i * (η ⟨i.val + 1, h⟩ - η i) ^ 2
      else 0

/-- Theorem 2b (Sturm–Liouville / Doob telescoping identity):
If `B p = λ₁ p`, `B v = λ₂ v`, and `p_i ≠ 0` for all `i`, then for every `r` with `r + 1 < m`,
`C_r (w_{r+1} - w_r) = (λ₁ - λ₂) ∑_{k > r} p_k^2 w_k` where `w_k = v_k / p_k`. -/
def DoobSturmLiouvilleTelescopeStmt : Prop :=
  ∀ {m : ℕ} (a b p v : Fin m → ℝ) (lam1 lam2 : ℝ),
    (∀ i, tridiagApply a b p i = lam1 * p i) →
    (∀ i, tridiagApply a b v i = lam2 * v i) →
    (∀ i, p i ≠ 0) →
    ∀ (r : Fin m) (hr : r.val + 1 < m),
      edgeConductance b p r * (v ⟨r.val + 1, hr⟩ / p ⟨r.val + 1, hr⟩ - v r / p r) =
      (lam1 - lam2) * ∑ k ∈ Finset.univ.filter (fun k : Fin m => r.val < k.val),
        p k ^ 2 * (v k / p k)

/-- Theorem 3 (`X-Æ-Split` exact discrete second-derivative identity):
If `B v = v` with `v_i ≠ 0` and `f_i ≠ 0`, then at every site `i : Fin m`,
`(B(v f))_i / (v_i f_i) - 1 = (C_i (f_{i+1} - f_i) - C_{i-1} (f_i - f_{i-1})) / (v_i^2 f_i)`
(with boundary flux terms vanishing at `i = 0` and `i = m - 1`). -/
def XAESplitSecondDerivativeStmt : Prop :=
  ∀ {m : ℕ} (a b v f : Fin m → ℝ),
    (∀ i, tridiagApply a b v i = v i) →
    (∀ i, v i ≠ 0) →
    (∀ i, f i ≠ 0) →
    ∀ i : Fin m,
      tridiagApply a b (fun k => v k * f k) i / (v i * f i) - 1 =
      ((if h : i.val + 1 < m then
          edgeConductance b v i * (f ⟨i.val + 1, h⟩ - f i)
        else 0)
       - (if h : 0 < i.val then
          edgeConductance b v ⟨i.val - 1, by omega⟩ * (f i - f ⟨i.val - 1, by omega⟩)
        else 0)) / (v i ^ 2 * f i)

end IE20
