import Mathlib

/- Logical part of F7d. Compilation pending.
   No numerical enclosure, analytic derivative test or existence theorem
   for the physical model is assumed to have been formalized. -/
namespace HorizonThreshold

def Best (f : ℝ → ℝ) (x : ℝ) : Prop :=
  0 < x ∧ ∀ y : ℝ, 0 < y → f y ≤ f x

-- At every interior point of every subinterval of the band there is
-- a point of that subinterval where the objective is strictly lower.
def NoValley (f : ℝ → ℝ) (L R : ℝ) : Prop :=
  ∀ a b x : ℝ, L ≤ a → b ≤ R → a < x → x < b →
    ∃ y ∈ Set.Icc a b, f y < f x

theorem no_pair (f : ℝ → ℝ) (L R : ℝ)
    (hc : ContinuousOn f (Set.Icc L R))
    (hv : NoValley f L R)
    (a b : ℝ) (ha : Best f a) (hb : Best f b)
    (hL : L ≤ a) (hR : b ≤ R) (hab : a < b) : False := by
  have sub : Set.Icc a b ⊆ Set.Icc L R := by
    intro x hx
    exact ⟨le_trans hL hx.1, le_trans hx.2 hR⟩
  have hmid : a < (a+b)/2 := by linarith
  have hmid' : (a+b)/2 < b := by linarith
  obtain ⟨y, hy, hdrop⟩ := hv a b ((a+b)/2) hL hR hmid hmid'
  have ne : (Set.Icc a b).Nonempty := ⟨y, hy⟩
  obtain ⟨x, hx, hmin⟩ := isCompact_Icc.exists_isMinOn ne (hc.mono sub)
  have low : f x < f ((a+b)/2) := lt_of_le_of_lt (hmin hy) hdrop
  have pos : 0 < (a+b)/2 := lt_trans ha.1 hmid
  have hxa : x ≠ a := by
    intro he
    rw [he] at low
    exact (not_lt_of_ge (ha.2 _ pos)) low
  have hxb : x ≠ b := by
    intro he
    rw [he] at low
    exact (not_lt_of_ge (hb.2 _ pos)) low
  obtain ⟨z, hz, hzlt⟩ := hv a b x hL hR
    (lt_of_le_of_ne hx.1 (Ne.symm hxa)) (lt_of_le_of_ne hx.2 hxb)
  exact (not_lt_of_ge (hmin hz)) hzlt

theorem unique_threshold (f : ℝ → ℝ) (L R : ℝ)
    (hc : ContinuousOn f (Set.Icc L R))
    (hex : ∃ x, Best f x)
    (hloc : ∀ x, Best f x → x ∈ Set.Icc L R)
    (hv : NoValley f L R) :
    ∃! x, Best f x := by
  obtain ⟨x, hx⟩ := hex
  refine ⟨x, hx, ?_⟩
  intro y hy
  rcases lt_trichotomy y x with h | h | h
  · exact (no_pair f L R hc hv y x hy hx (hloc y hy).1 (hloc x hx).2 h).elim
  · exact h
  · exact (no_pair f L R hc hv x y hx hy (hloc x hx).1 (hloc y hy).2 h).elim

#print axioms no_pair
#print axioms unique_threshold
end HorizonThreshold
