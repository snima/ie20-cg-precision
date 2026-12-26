import Mathlib
import Challenge
import Proof.DoobDirichlet

/-!
# Proof of Theorem 3 (`X-Æ-Split` Exact Discrete Second-Derivative Identity)
-/

namespace IE20.Proof

theorem xae_split_second_derivative : XAESplitSecondDerivativeStmt := by
  intro m a b v f hv hvne hfne i
  have hflux := pointwise_doob_flux a b v f 1 (by
    intro k
    rw [one_mul]
    exact hv k) i
  have hcomm : (fun k => f k * v k) = (fun k => v k * f k) := by
    ext k
    ring
  rw [hcomm, one_mul] at hflux
  have hnum :
      v i * (tridiagApply a b (fun k => v k * f k) i - v i * f i) =
      (if h : i.val + 1 < m then
        edgeConductance b v i * (f ⟨i.val + 1, h⟩ - f i)
       else 0)
      - (if h : 0 < i.val then
        edgeConductance b v ⟨i.val - 1, by omega⟩ * (f i - f ⟨i.val - 1, by omega⟩)
       else 0) := by
    linarith
  have hv_ne : v i ≠ 0 := hvne i
  have hf_ne : f i ≠ 0 := hfne i
  have hvf_ne : v i * f i ≠ 0 := mul_ne_zero hv_ne hf_ne
  have hv2f_ne : v i ^ 2 * f i ≠ 0 := mul_ne_zero (pow_ne_zero 2 hv_ne) hf_ne
  rw [div_sub_one hvf_ne]
  rw [div_eq_div_iff hvf_ne hv2f_ne]
  have hcalc :
      (tridiagApply a b (fun k => v k * f k) i - v i * f i) * (v i ^ 2 * f i) =
      v i * (tridiagApply a b (fun k => v k * f k) i - v i * f i) * (v i * f i) := by ring
  rw [hcalc, hnum]

end IE20.Proof
