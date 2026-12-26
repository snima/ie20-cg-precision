import Mathlib
import Challenge

/-!
# Proof of Theorem 2 (Doob Dirichlet Form & Sturm–Liouville Telescoping)
-/

namespace IE20.Proof

open scoped BigOperators

/-- Pointwise Doob Laplacian identity: if `B p = λ₁ p`, then at every site `i`,
`((λ₁ I - B)(η p))_i = b_i p_{i+1} (η_i - η_{i+1}) + b_{i-1} p_{i-1} (η_i - η_{i-1})`. -/
lemma pointwise_doob_laplacian {m : ℕ} (a b p η : Fin m → ℝ) (lam1 : ℝ)
    (hp : ∀ i, tridiagApply a b p i = lam1 * p i) (i : Fin m) :
    lam1 * (η i * p i) - tridiagApply a b (fun k => η k * p k) i =
      (if h : i.val + 1 < m then
        b i * p ⟨i.val + 1, h⟩ * (η i - η ⟨i.val + 1, h⟩)
       else 0)
      + (if h : 0 < i.val then
        b ⟨i.val - 1, by omega⟩ * p ⟨i.val - 1, by omega⟩ *
          (η i - η ⟨i.val - 1, by omega⟩)
       else 0) := by
  have hpi := hp i
  unfold tridiagApply at hpi ⊢
  have hscale : lam1 * (η i * p i) = η i * (lam1 * p i) := by ring
  rw [hscale, ← hpi]
  split_ifs <;> ring

/-- Pointwise flux identity: multiplying the Doob Laplacian by `p_i` expresses it as
a discrete divergence of edge fluxes `C_i (η_{i+1} - η_i)`. -/
lemma pointwise_doob_flux {m : ℕ} (a b p η : Fin m → ℝ) (lam1 : ℝ)
    (hp : ∀ i, tridiagApply a b p i = lam1 * p i) (i : Fin m) :
    p i * (lam1 * (η i * p i) - tridiagApply a b (fun k => η k * p k) i) =
      (if h : 0 < i.val then
        edgeConductance b p ⟨i.val - 1, by omega⟩ * (η i - η ⟨i.val - 1, by omega⟩)
       else 0)
      - (if h : i.val + 1 < m then
        edgeConductance b p i * (η ⟨i.val + 1, h⟩ - η i)
       else 0) := by
  rw [pointwise_doob_laplacian a b p η lam1 hp i]
  unfold edgeConductance
  have hi := i.isLt
  by_cases h1 : i.val + 1 < m <;> by_cases h2 : 0 < i.val
  · have h3 : (⟨i.val - 1, by omega⟩ : Fin m).val + 1 < m := by dsimp; omega
    have hfin : (⟨(⟨i.val - 1, by omega⟩ : Fin m).val + 1, h3⟩ : Fin m) = i := by
      apply Fin.ext; dsimp; omega
    simp only [h1, h2, h3, dite_true, hfin]
    ring
  · simp only [h1, h2, dite_true, dite_false]
    ring
  · have h3 : (⟨i.val - 1, by omega⟩ : Fin m).val + 1 < m := by dsimp; omega
    have hfin : (⟨(⟨i.val - 1, by omega⟩ : Fin m).val + 1, h3⟩ : Fin m) = i := by
      apply Fin.ext; dsimp; omega
    simp only [h1, h2, h3, dite_true, dite_false, hfin]
    ring
  · simp only [h1, h2, dite_false]
    ring

/-- Index-shifting lemma for summing left-shifted edge terms over `Fin m`. -/
private lemma sum_shift_left {m : ℕ} (F : Fin m → ℝ) :
    ∑ i : Fin m, (if _h : 0 < i.val then F ⟨i.val - 1, by omega⟩ else 0) =
    ∑ i : Fin m, (if _h : i.val + 1 < m then F i else 0) := by
  have h1 :
      ∑ i : Fin m, (if h : 0 < i.val then F ⟨i.val - 1, by omega⟩ else 0) =
      ∑ i ∈ Finset.univ.filter (fun i : Fin m => 0 < i.val), F ⟨i.val - 1, by omega⟩ := by
    rw [← Finset.sum_filter_add_sum_filter_not Finset.univ (fun i : Fin m => 0 < i.val)]
    have hz :
        ∑ i ∈ Finset.univ.filter (fun i : Fin m => ¬ (0 < i.val)),
          (if h : 0 < i.val then F ⟨i.val - 1, by omega⟩ else 0) = 0 := by
      apply Finset.sum_eq_zero
      intro i hi
      have hnot := (Finset.mem_filter.mp hi).2
      simp [hnot]
    rw [hz, add_zero]
    apply Finset.sum_congr rfl
    intro i hi
    have hpos := (Finset.mem_filter.mp hi).2
    simp [hpos]
  have h2 :
      ∑ i : Fin m, (if h : i.val + 1 < m then F i else 0) =
      ∑ i ∈ Finset.univ.filter (fun i : Fin m => i.val + 1 < m), F i := by
    rw [← Finset.sum_filter_add_sum_filter_not Finset.univ (fun i : Fin m => i.val + 1 < m)]
    have hz :
        ∑ i ∈ Finset.univ.filter (fun i : Fin m => ¬ (i.val + 1 < m)),
          (if h : i.val + 1 < m then F i else 0) = 0 := by
      apply Finset.sum_eq_zero
      intro i hi
      have hnot := (Finset.mem_filter.mp hi).2
      simp [hnot]
    rw [hz, add_zero]
    apply Finset.sum_congr rfl
    intro i hi
    have hlt := (Finset.mem_filter.mp hi).2
    simp [hlt]
  rw [h1, h2]
  refine Finset.sum_bij (fun (i : Fin m) (hi : i ∈ Finset.univ.filter (fun i : Fin m => 0 < i.val)) =>
      (⟨i.val - 1, by
        have := (Finset.mem_filter.mp hi).2
        omega⟩ : Fin m)) ?_ ?_ ?_ ?_
  · intro i hi
    have hpos := (Finset.mem_filter.mp hi).2
    simp only [Finset.mem_filter, Finset.mem_univ, true_and]
    omega
  · intro i1 hi1 i2 hi2 heq
    have h1' := (Finset.mem_filter.mp hi1).2
    have h2' := (Finset.mem_filter.mp hi2).2
    apply Fin.ext
    have hval := congrArg Fin.val heq
    dsimp at hval
    omega
  · intro j hj
    have hlt := (Finset.mem_filter.mp hj).2
    refine ⟨⟨j.val + 1, hlt⟩, ?_, ?_⟩
    · simp only [Finset.mem_filter, Finset.mem_univ, true_and]
      omega
    · apply Fin.ext
      simp
  · intro i hi
    rfl

theorem doob_dirichlet_identity : DoobDirichletIdentityStmt := by
  intro m a b p η lam1 hp
  have hpt :
      ∀ i : Fin m,
        η i * p i * (lam1 * (η i * p i) - tridiagApply a b (fun k => η k * p k) i) =
        (if h : i.val + 1 < m then
          edgeConductance b p i * η i * (η i - η ⟨i.val + 1, h⟩)
         else 0)
        + (if h : 0 < i.val then
          edgeConductance b p ⟨i.val - 1, by omega⟩ * η i * (η i - η ⟨i.val - 1, by omega⟩)
         else 0) := by
    intro i
    have hflux := pointwise_doob_flux a b p η lam1 hp i
    have hmul :
        η i * p i * (lam1 * (η i * p i) - tridiagApply a b (fun k => η k * p k) i) =
        η i * (p i * (lam1 * (η i * p i) - tridiagApply a b (fun k => η k * p k) i)) := by ring
    rw [hmul, hflux]
    split_ifs <;> ring
  calc
    ∑ i : Fin m, η i * p i * (lam1 * (η i * p i) - tridiagApply a b (fun k => η k * p k) i)
      = (∑ i : Fin m,
          if h : i.val + 1 < m then
            edgeConductance b p i * η i * (η i - η ⟨i.val + 1, h⟩)
          else 0)
        + (∑ i : Fin m,
          if h : 0 < i.val then
            edgeConductance b p ⟨i.val - 1, by omega⟩ * η i * (η i - η ⟨i.val - 1, by omega⟩)
          else 0) := by
        rw [← Finset.sum_add_distrib]
        exact Finset.sum_congr rfl (fun i _ => hpt i)
    _ = (∑ i : Fin m,
          if h : i.val + 1 < m then
            edgeConductance b p i * η i * (η i - η ⟨i.val + 1, h⟩)
          else 0)
        + (∑ i : Fin m,
          if h : i.val + 1 < m then
            edgeConductance b p i * η ⟨i.val + 1, h⟩ * (η ⟨i.val + 1, h⟩ - η i)
          else 0) := by
        congr 1
        let F : Fin m → ℝ := fun j =>
          if h : j.val + 1 < m then
            edgeConductance b p j * η ⟨j.val + 1, h⟩ * (η ⟨j.val + 1, h⟩ - η j)
          else 0
        have hL :
            ∑ i : Fin m,
              (if h : 0 < i.val then
                edgeConductance b p ⟨i.val - 1, by omega⟩ * η i * (η i - η ⟨i.val - 1, by omega⟩)
               else 0) =
            ∑ i : Fin m, (if h : 0 < i.val then F ⟨i.val - 1, by omega⟩ else 0) := by
          apply Finset.sum_congr rfl
          intro i _
          by_cases hpos : 0 < i.val
          · have hi := i.isLt
            simp only [hpos, dite_true, F]
            have hlt : i.val - 1 + 1 < m := by omega
            simp only [hlt, dite_true]
            have hfin : (⟨i.val - 1 + 1, hlt⟩ : Fin m) = i := by
              apply Fin.ext; dsimp; omega
            rw [hfin]
          · simp [hpos]
        have hR :
            ∑ i : Fin m, (if h : i.val + 1 < m then F i else 0) =
            ∑ i : Fin m,
              (if h : i.val + 1 < m then
                edgeConductance b p i * η ⟨i.val + 1, h⟩ * (η ⟨i.val + 1, h⟩ - η i)
               else 0) := by
          apply Finset.sum_congr rfl
          intro i _
          by_cases hlt : i.val + 1 < m
          · simp [hlt, F]
          · simp [hlt]
        rw [hL, sum_shift_left F, hR]
    _ = ∑ i : Fin m,
          if h : i.val + 1 < m then
            edgeConductance b p i * (η ⟨i.val + 1, h⟩ - η i) ^ 2
          else 0 := by
        rw [← Finset.sum_add_distrib]
        apply Finset.sum_congr rfl
        intro i _
        split_ifs <;> ring

/-- Finite telescoping on `ℕ`: `∑_{k = r + 1}^{m - 1} (g (k - 1) - g k) = g r - g (m - 1)`. -/
private lemma nat_telescope (g : ℕ → ℝ) :
    ∀ (d r : ℕ),
      ∑ k ∈ Finset.Ico (r + 1) (r + 1 + d), (g (k - 1) - g k) = g r - g (r + d)
  | 0, r => by simp
  | d + 1, r => by
    have hstep : r + 1 + (d + 1) = (r + 1 + d) + 1 := by omega
    rw [hstep, Finset.sum_Ico_succ_top (by omega)]
    rw [nat_telescope g d r]
    have hsub : r + 1 + d - 1 = r + d := by omega
    rw [hsub]
    have hadd : r + (d + 1) = r + 1 + d := by omega
    rw [hadd]
    ring

theorem doob_sturm_liouville_telescope : DoobSturmLiouvilleTelescopeStmt := by
  intro m a b p v lam1 lam2 hp hv hpne r hr
  let w : Fin m → ℝ := fun k => v k / p k
  have hvw : (fun k => w k * p k) = v := by
    ext k
    simp only [w]
    exact div_mul_cancel₀ (v k) (hpne k)
  let g : ℕ → ℝ := fun n =>
    if h : n + 1 < m then
      edgeConductance b p ⟨n, by omega⟩ * (w ⟨n + 1, h⟩ - w ⟨n, by omega⟩)
    else 0
  have hterm :
      ∀ k : Fin m, r.val < k.val →
        (lam1 - lam2) * (p k ^ 2 * w k) = g (k.val - 1) - g k.val := by
    intro k hk
    have hflux := pointwise_doob_flux a b p w lam1 hp k
    have hv_eq : w k * p k = v k := div_mul_cancel₀ (v k) (hpne k)
    rw [hvw, hv k, hv_eq] at hflux
    have hlhs :
        p k * (lam1 * v k - lam2 * v k) = (lam1 - lam2) * (p k ^ 2 * w k) := by
      rw [← hv_eq]
      ring
    rw [← hlhs, hflux]
    have hpos : 0 < k.val := by omega
    have hklt := k.isLt
    simp only [hpos, dite_true, g]
    have hlt1 : k.val - 1 + 1 < m := by omega
    simp only [hlt1, dite_true]
    have hfin : (⟨k.val - 1 + 1, hlt1⟩ : Fin m) = k := by
      apply Fin.ext; dsimp; omega
    rw [hfin]
  have hsum_eq :
      (lam1 - lam2) * ∑ k ∈ Finset.univ.filter (fun k : Fin m => r.val < k.val),
        p k ^ 2 * w k =
      ∑ k ∈ Finset.Ico (r.val + 1) m, (g (k - 1) - g k) := by
    rw [Finset.mul_sum]
    refine Finset.sum_bij (fun (k : Fin m) _ => k.val) ?_ ?_ ?_ ?_
    · intro k hk
      have hgt := (Finset.mem_filter.mp hk).2
      simp only [Finset.mem_Ico]
      exact ⟨by omega, k.isLt⟩
    · intro k1 _ k2 _ heq
      exact Fin.ext heq
    · intro n hn
      simp only [Finset.mem_Ico] at hn
      refine ⟨⟨n, hn.2⟩, ?_, rfl⟩
      simp only [Finset.mem_filter, Finset.mem_univ, true_and]
      omega
    · intro k hk
      exact hterm k (Finset.mem_filter.mp hk).2
  have hIco : Finset.Ico (r.val + 1) m = Finset.Ico (r.val + 1) (r.val + 1 + (m - (r.val + 1))) := by
    congr 1
    omega
  have htel : ∑ k ∈ Finset.Ico (r.val + 1) m, (g (k - 1) - g k) = g r.val - g (m - 1) := by
    rw [hIco, nat_telescope g (m - (r.val + 1)) r.val]
    have hlast : r.val + (m - (r.val + 1)) = m - 1 := by omega
    rw [hlast]
  have hgm : g (m - 1) = 0 := by
    simp only [g]
    have hnot : ¬ (m - 1 + 1 < m) := by omega
    simp [hnot]
  have hgr : g r.val = edgeConductance b p r * (w ⟨r.val + 1, hr⟩ - w r) := by
    simp only [g, hr, dite_true]
  rw [hsum_eq, htel, hgm, sub_zero, hgr]

end IE20.Proof
