import Mathlib
namespace HorizonSpectral

-- Quadratic forms evaluated at a common nonzero vector.
theorem ratio_bounds (e f s : ℝ) (he : 0 < e) (hf : 0 < f)
    (h : e + f = 2*s) : 0 < e/s ∧ e/s < 2 := by
  have hs : 0 < s := by linarith
  exact ⟨div_pos he hs, (div_lt_iff₀ hs).2 (by linarith)⟩

-- A generalized eigenvector of E relative to S remains one for 2S-E.
theorem reflected {V : Type*} [AddCommGroup V] [Module ℝ V]
    (E F S : V →ₗ[ℝ] V) (x : V) (l : ℝ)
    (h : E x + F x = (2 : ℝ) • S x) (hx : E x = l • S x) :
    F x = (2-l) • S x := by
  rw [sub_smul, ← hx, ← h]
  abel

#print axioms ratio_bounds
#print axioms reflected
end HorizonSpectral
