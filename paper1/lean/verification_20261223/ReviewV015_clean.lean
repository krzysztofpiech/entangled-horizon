import Mathlib

/-!
Scalar lemmas for the analytic proofs in v0.15.
The original file passed Lean on 2026-12-23. This cleanup removes only the
unused tactic identified by the original build log; compile this copy separately.
These lemmas do not formalize the Fourier integral, the phase derivative or
the interval certificates.
-/
namespace HorizonReviewV015

theorem phase_poly_pos (A : ℝ) (hA : 13/5 ≤ A) :
    0 < 6*A^2 - (671/100)*A - (7/1000)*(A+11/10) := by
  nlinarith [sq_nonneg (A-(13/5 : ℝ))]

theorem phase_disk_radius :
    (11/26 : ℝ) < 9/20 - (9/20)^3/6 := by
  norm_num

theorem four_levels_endpoint (p x : ℝ)
    (hp1 : 314/100 < p) (hp2 : p < 22/7)
    (hx1 : -(645/100) < x) (hx2 : x < -(555/100)) :
    -(9*p/4) < x ∧ x < -(7*p/4) := by
  constructor <;> linarith

theorem root_coefficient (bA bB M : ℝ) (hs : 1/2 ≤ bA+bB)
    (hA : |bA| ≤ M) (hB : |bB| ≤ M) : 1/4 ≤ M := by
  have ha := le_trans (le_abs_self bA) hA
  have hb := le_trans (le_abs_self bB) hB
  linarith

theorem normalized_det (a b c d : ℝ) (h : a*d-b*c ≠ 0) :
    (a/(a*d-b*c))*d - (b/(a*d-b*c))*c = 1 := by
  field_simp [h]

#print axioms phase_poly_pos
#print axioms phase_disk_radius
#print axioms four_levels_endpoint
#print axioms root_coefficient
#print axioms normalized_det

end HorizonReviewV015
