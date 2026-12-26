import Mathlib
import Challenge

/-!
# Proof of Theorem 1 (Binomial-Sieve Passband & Coefficient Bounds)
-/

namespace IE20.Proof

open scoped BigOperators

private lemma binomial_sum_one (r : ℕ) (x : ℝ) :
    ∑ j ∈ Finset.range (r + 1),
      (Nat.choose r j : ℝ) * x ^ j * (1 - x) ^ (r - j) = 1 := by
  have h := add_pow x (1 - x) r
  have h1 : x + (1 - x) = 1 := by ring
  rw [h1, one_pow] at h
  calc
    ∑ j ∈ Finset.range (r + 1),
        (Nat.choose r j : ℝ) * x ^ j * (1 - x) ^ (r - j)
      = ∑ j ∈ Finset.range (r + 1),
          x ^ j * (1 - x) ^ (r - j) * (Nat.choose r j : ℝ) := by
        apply Finset.sum_congr rfl
        intro j _
        ring
    _ = 1 := h.symm

private lemma one_sub_binomialSieve_eq (r : ℕ) (x : ℝ) :
    1 - binomialSieve r x =
      ∑ j ∈ Finset.range ((r + 3) / 4),
        (Nat.choose r j : ℝ) * x ^ j * (1 - x) ^ (r - j) := by
  have hsplit :
      ∑ j ∈ Finset.range (r + 1),
          (Nat.choose r j : ℝ) * x ^ j * (1 - x) ^ (r - j)
      = ∑ j ∈ Finset.range ((r + 3) / 4),
          (Nat.choose r j : ℝ) * x ^ j * (1 - x) ^ (r - j)
      + ∑ j ∈ Finset.Icc ((r + 3) / 4) r,
          (Nat.choose r j : ℝ) * x ^ j * (1 - x) ^ (r - j) := by
    have hdisj : Disjoint (Finset.range ((r + 3) / 4)) (Finset.Icc ((r + 3) / 4) r) := by
      rw [Finset.disjoint_left]
      intro j hj1 hj2
      simp only [Finset.mem_range, Finset.mem_Icc] at hj1 hj2
      omega
    have hunion :
        Finset.range ((r + 3) / 4) ∪ Finset.Icc ((r + 3) / 4) r = Finset.range (r + 1) := by
      ext j
      simp only [Finset.mem_union, Finset.mem_range, Finset.mem_Icc]
      omega
    rw [← Finset.sum_union hdisj, hunion]
  rw [binomialSieve]
  have hone := binomial_sum_one r x
  linarith

private lemma tail_nonneg (r : ℕ) (x : ℝ) (hx0 : 0 ≤ x) (hx1 : x ≤ 1) :
    0 ≤ 1 - binomialSieve r x := by
  rw [one_sub_binomialSieve_eq]
  apply Finset.sum_nonneg
  intro j _
  apply mul_nonneg
  · apply mul_nonneg
    · exact Nat.cast_nonneg _
    · exact pow_nonneg hx0 j
  · exact pow_nonneg (sub_nonneg.mpr hx1) (r - j)

private lemma tail_le_rpow (r : ℕ) (x : ℝ) (hx0 : 0 ≤ x) (hx1 : x ≤ 1) :
    1 - binomialSieve r x ≤ (2 : ℝ) ^ ((r : ℝ) / 4) * (1 - x / 2) ^ r := by
  rw [one_sub_binomialSieve_eq]
  have hterm :
      ∀ j ∈ Finset.range ((r + 3) / 4),
        (Nat.choose r j : ℝ) * x ^ j * (1 - x) ^ (r - j) ≤
        (2 : ℝ) ^ ((r : ℝ) / 4) *
          ((Nat.choose r j : ℝ) * (x / 2) ^ j * (1 - x) ^ (r - j)) := by
    intro j hj
    simp only [Finset.mem_range] at hj
    have hj4 : 4 * j ≤ r := by omega
    have hpow_le : (2 : ℝ) ^ j ≤ (2 : ℝ) ^ ((r : ℝ) / 4) := by
      rw [← Real.rpow_natCast (2 : ℝ) j]
      apply Real.rpow_le_rpow_of_exponent_le (by norm_num : (1 : ℝ) ≤ 2)
      have hcast : (4 * j : ℝ) ≤ (r : ℝ) := by exact_mod_cast hj4
      linarith
    have h2j_pos : (0 : ℝ) < (2 : ℝ) ^ j := by positivity
    have h1_le : (1 : ℝ) ≤ (2 : ℝ) ^ ((r : ℝ) / 4) / (2 : ℝ) ^ j := by
      rw [one_le_div h2j_pos]
      exact hpow_le
    have hnonneg : 0 ≤ (Nat.choose r j : ℝ) * x ^ j * (1 - x) ^ (r - j) := by
      apply mul_nonneg
      · apply mul_nonneg (Nat.cast_nonneg _) (pow_nonneg hx0 j)
      · exact pow_nonneg (sub_nonneg.mpr hx1) (r - j)
    have hrhs :
        (2 : ℝ) ^ ((r : ℝ) / 4) * ((Nat.choose r j : ℝ) * (x / 2) ^ j * (1 - x) ^ (r - j)) =
        ((2 : ℝ) ^ ((r : ℝ) / 4) / (2 : ℝ) ^ j) *
          ((Nat.choose r j : ℝ) * x ^ j * (1 - x) ^ (r - j)) := by
      rw [div_pow]
      ring
    rw [hrhs]
    nlinarith
  calc
    ∑ j ∈ Finset.range ((r + 3) / 4),
        (Nat.choose r j : ℝ) * x ^ j * (1 - x) ^ (r - j)
      ≤ ∑ j ∈ Finset.range ((r + 3) / 4),
          (2 : ℝ) ^ ((r : ℝ) / 4) *
            ((Nat.choose r j : ℝ) * (x / 2) ^ j * (1 - x) ^ (r - j)) :=
        Finset.sum_le_sum hterm
    _ = (2 : ℝ) ^ ((r : ℝ) / 4) *
        ∑ j ∈ Finset.range ((r + 3) / 4),
          (Nat.choose r j : ℝ) * (x / 2) ^ j * (1 - x) ^ (r - j) := by
        rw [Finset.mul_sum]
    _ ≤ (2 : ℝ) ^ ((r : ℝ) / 4) *
        ∑ j ∈ Finset.range (r + 1),
          (Nat.choose r j : ℝ) * (x / 2) ^ j * (1 - x) ^ (r - j) := by
        apply mul_le_mul_of_nonneg_left _ (by positivity)
        apply Finset.sum_le_sum_of_subset_of_nonneg
        · intro j hj
          simp only [Finset.mem_range] at hj ⊢
          omega
        · intro j _ _
          apply mul_nonneg
          · apply mul_nonneg (Nat.cast_nonneg _) (pow_nonneg (by linarith) j)
          · exact pow_nonneg (sub_nonneg.mpr hx1) (r - j)
    _ = (2 : ℝ) ^ ((r : ℝ) / 4) * (1 - x / 2) ^ r := by
        congr 1
        have h := add_pow (x / 2) (1 - x) r
        have h1 : x / 2 + (1 - x) = 1 - x / 2 := by ring
        rw [h1] at h
        rw [h]
        apply Finset.sum_congr rfl
        intro j _
        ring

theorem binomial_sieve_defect_rpow : BinomialSieveDefectRpowStmt := by
  intro r x hx_lo hx_hi
  exact tail_le_rpow r x (by linarith) hx_hi

theorem binomial_sieve_defect_pow4 : BinomialSieveDefectPow4Stmt := by
  intro r x hx_lo hx_hi
  have hnonneg : 0 ≤ 1 - binomialSieve r x := tail_nonneg r x (by linarith) hx_hi
  refine ⟨hnonneg, ?_⟩
  have h1 : 1 - binomialSieve r x ≤ (2 : ℝ) ^ ((r : ℝ) / 4) * (3 / 4 : ℝ) ^ r := by
    calc
      1 - binomialSieve r x ≤ (2 : ℝ) ^ ((r : ℝ) / 4) * (1 - x / 2) ^ r :=
        tail_le_rpow r x (by linarith) hx_hi
      _ ≤ (2 : ℝ) ^ ((r : ℝ) / 4) * (3 / 4 : ℝ) ^ r := by
        apply mul_le_mul_of_nonneg_left _ (by positivity)
        apply pow_le_pow_left₀ (by linarith) (by linarith) r
  have hpow4 : (1 - binomialSieve r x) ^ 4 ≤ ((2 : ℝ) ^ ((r : ℝ) / 4) * (3 / 4 : ℝ) ^ r) ^ 4 :=
    pow_le_pow_left₀ hnonneg h1 4
  have hrhs : ((2 : ℝ) ^ ((r : ℝ) / 4) * (3 / 4 : ℝ) ^ r) ^ 4 = (81 / 128 : ℝ) ^ r := by
    rw [mul_pow]
    have h2 : ((2 : ℝ) ^ ((r : ℝ) / 4)) ^ (4 : ℕ) = (2 : ℝ) ^ r := by
      rw [← Real.rpow_natCast ((2 : ℝ) ^ ((r : ℝ) / 4)) 4,
          ← Real.rpow_mul (by norm_num : (0 : ℝ) ≤ 2)]
      have hexp : (r : ℝ) / 4 * (4 : ℕ) = (r : ℝ) := by
        push_cast
        ring
      rw [hexp, Real.rpow_natCast]
    rw [h2, ← pow_mul, mul_comm r 4, pow_mul, ← mul_pow]
    congr 1
    norm_num
  linarith

theorem binomial_sieve_l1_bound : BinomialSieveL1BoundStmt := by
  intro r
  calc
    ∑ j ∈ Finset.Icc ((r + 3) / 4) r, (Nat.choose r j : ℝ) * (2 : ℝ) ^ j
      ≤ ∑ j ∈ Finset.range (r + 1), (Nat.choose r j : ℝ) * (2 : ℝ) ^ j := by
        apply Finset.sum_le_sum_of_subset_of_nonneg
        · intro j hj
          simp only [Finset.mem_Icc, Finset.mem_range] at hj ⊢
          omega
        · intro j _ _
          positivity
    _ = (3 : ℝ) ^ r := by
        have h := add_pow (2 : ℝ) (1 : ℝ) r
        have h1 : (2 : ℝ) + 1 = 3 := by norm_num
        rw [h1] at h
        rw [h]
        apply Finset.sum_congr rfl
        intro j _
        rw [one_pow, mul_one]
        ring

end IE20.Proof
