import Mathlib
import F7_audit.Copilot.F7d_stage3.F7dStage3

/-!
Candidate stage 4, not compiled here. The numerical interval proof supplies
the explicit premises, not Lean. This module connects those premises to
strict interior localization, existence, uniqueness, stationary point,
negative curvature, and transfer through a strictly decreasing objective.
-/
namespace HorizonThreshold

noncomputable def F7dL : ℝ := 11 / 128
noncomputable def F7dR : ℝ := 37 / 256
noncomputable def F7dWideL : ℝ := 1 / 2 ^ 34
noncomputable def F7dAnchor : ℝ := 3 / 32

-- Exactly the pointwise disjunction used by the checker inside the band.
def DerivativeOrBend (f : ℝ → ℝ) (x : ℝ) : Prop :=
  (∃ d : ℝ, HasDerivAt f d x ∧ d ≠ 0) ∨
  (∃ d : ℝ, HasDerivAt f (deriv f x) x ∧
    HasDerivAt (deriv f) d x ∧ d < 0)

structure F7dPremises (f : ℝ → ℝ) : Prop where
  cont : ContinuousOn f (Set.Icc F7dWideL 1)
  tail : ∀ y : ℝ, 0 < y → y ∉ Set.Icc F7dWideL 1 → f y < f F7dAnchor
  -- OUTSIDE THE OPEN band, including both endpoints:
  outside : ∀ y : ℝ, 0 < y → y ∉ Set.Ioo F7dL F7dR →
    f y < f F7dAnchor ∨ (∃ d : ℝ, HasDerivAt f d y ∧ d ≠ 0)
  inside : ∀ y : ℝ, y ∈ Set.Ioo F7dL F7dR → DerivativeOrBend f y

theorem best_is_local_max_positive {f : ℝ → ℝ} {x : ℝ}
    (hx : Best f x) : IsLocalMax f x := by
  change ∀ᶠ y in nhds x, f y ≤ f x
  rw [Metric.eventually_nhds_iff]
  refine ⟨x / 2, by linarith [hx.1], ?_⟩
  intro y hy
  have hdist : |y - x| < x / 2 := by
    simpa [Real.dist_eq] using hy
  have hp := (abs_lt.mp hdist).1
  have hypos : 0 < y := by linarith [hx.1]
  exact hx.2 y hypos

theorem derivative_or_bend_no_min {f : ℝ → ℝ} {x : ℝ}
    (hc : DerivativeOrBend f x) : ¬ IsLocalMin f x := by
  intro hmin
  rcases hc with ⟨d, hd, hn⟩ | ⟨d, hfirst, hsecond, hneg⟩
  · exact hn (hmin.hasDerivAt_eq_zero hd)
  · have hz : deriv f x = 0 := hmin.hasDerivAt_eq_zero hfirst
    exact no_local_min_of_negative_second_derivative hmin hz
      hfirst.continuousAt hsecond hneg

theorem F7d_best_in_open {f : ℝ → ℝ}
    (h : F7dPremises f) (x : ℝ) (hx : Best f x) :
    x ∈ Set.Ioo F7dL F7dR := by
  by_contra hout
  rcases h.outside x hx.1 hout with hvalue | ⟨d, hd, hn⟩
  · exact (not_lt_of_ge (hx.2 F7dAnchor (by norm_num [F7dAnchor]))) hvalue
  · exact hn ((best_is_local_max_positive hx).hasDerivAt_eq_zero hd)

theorem F7d_stationary_bend {f : ℝ → ℝ}
    (h : F7dPremises f) (x : ℝ) (hx : Best f x) :
    deriv f x = 0 ∧ deriv (deriv f) x < 0 := by
  have hmax := best_is_local_max_positive hx
  rcases h.inside x (F7d_best_in_open h x hx) with
    ⟨d, hd, hn⟩ | ⟨d, hfirst, hsecond, hneg⟩
  · exact False.elim (hn (hmax.hasDerivAt_eq_zero hd))
  · refine ⟨hmax.hasDerivAt_eq_zero hfirst, ?_⟩
    rw [hsecond.deriv]
    exact hneg

theorem F7d_unique_best (f : ℝ → ℝ) (h : F7dPremises f) :
    ∃! x, Best f x := by
  have hex : ∃ x, Best f x :=
    exists_best_of_band_at f F7dWideL 1 F7dAnchor
      (by norm_num [F7dWideL]) (by norm_num [F7dWideL])
      (by norm_num [F7dWideL, F7dAnchor, Set.mem_Icc]) h.cont h.tail
  have hnested : Set.Icc F7dL F7dR ⊆ Set.Icc F7dWideL 1 := by
    intro x hx
    exact ⟨le_trans (by norm_num [F7dWideL, F7dL]) hx.1,
      le_trans hx.2 (by norm_num [F7dR])⟩
  have hloc : ∀ x, Best f x → x ∈ Set.Icc F7dL F7dR := by
    intro x hx
    have ho := F7d_best_in_open h x hx
    exact ⟨le_of_lt ho.1, le_of_lt ho.2⟩
  have hnomin : ∀ x : ℝ, F7dL < x → x < F7dR → ¬ IsLocalMin f x := by
    intro x hl hr
    exact derivative_or_bend_no_min (h.inside x ⟨hl, hr⟩)
  have hvalley := no_valley_of_local_strict_drop f F7dL F7dR
    (local_strict_drop_of_no_local_min hnomin)
  exact unique_threshold f F7dL F7dR (h.cont.mono hnested) hex hloc hvalley

-- Stronger than uniqueness confined to the band: the maximizer is unique
-- among all positive q, and is strictly inside the certified band.
theorem F7d_full_conclusion (f : ℝ → ℝ) (h : F7dPremises f) :
    ∃ x : ℝ, Best f x ∧ x ∈ Set.Ioo F7dL F7dR ∧
      deriv f x = 0 ∧ deriv (deriv f) x < 0 ∧
      (∀ y : ℝ, Best f y → y = x) := by
  obtain ⟨x, hx, hu⟩ := F7d_unique_best f h
  obtain ⟨hz, hb⟩ := F7d_stationary_bend h x hx
  exact ⟨x, hx, F7d_best_in_open h x hx, hz, hb, hu⟩

-- The certificate is intended to provide these premises pointwise
-- for EVERY real u in [0,1], not just at archived preparation nodes.
theorem F7d_uniform_conclusion (f : ℝ → ℝ → ℝ)
    (h : ∀ u ∈ Set.Icc (0 : ℝ) 1, F7dPremises (f u)) :
    ∀ u ∈ Set.Icc (0 : ℝ) 1, ∃ x : ℝ,
      Best (f u) x ∧ x ∈ Set.Ioo F7dL F7dR ∧
      deriv (f u) x = 0 ∧ deriv (deriv (f u)) x < 0 ∧
      (∀ y : ℝ, Best (f u) y → y = x) := by
  intro u hu
  exact F7d_full_conclusion (f u) (h u hu)

def LeastError (e : ℝ → ℝ) (x : ℝ) : Prop :=
  0 < x ∧ ∀ y : ℝ, 0 < y → e x ≤ e y

-- Generic transfer from maximum mu to minimum Bayes error. Exact analytic
-- monotonicity of the specific homodyne formula is a separate premise.
theorem best_iff_least_error_of_strictAnti {f p : ℝ → ℝ} {x : ℝ}
    (hanti : StrictAntiOn p (Set.Ioo (0 : ℝ) 1))
    (hrange : ∀ q : ℝ, 0 < q → f q ∈ Set.Ioo (0 : ℝ) 1) :
    Best f x ↔ LeastError (fun q => p (f q)) x := by
  constructor
  · intro hx
    refine ⟨hx.1, ?_⟩
    intro y hy
    rcases lt_or_eq_of_le (hx.2 y hy) with hlt | heq
    · exact le_of_lt (hanti (hrange y hy) (hrange x hx.1) hlt)
    · exact le_of_eq (congrArg p heq.symm)
  · intro hx
    refine ⟨hx.1, ?_⟩
    intro y hy
    by_contra hn
    have hlt : f x < f y := lt_of_not_ge hn
    exact (not_lt_of_ge (hx.2 y hy)) (hanti (hrange x hx.1) (hrange y hy) hlt)

theorem F7d_unique_least_error (f p : ℝ → ℝ)
    (h : F7dPremises f) (hanti : StrictAntiOn p (Set.Ioo (0 : ℝ) 1))
    (hrange : ∀ q : ℝ, 0 < q → f q ∈ Set.Ioo (0 : ℝ) 1) :
    ∃! x, LeastError (fun q => p (f q)) x := by
  obtain ⟨x, hx, hu⟩ := F7d_unique_best f h
  refine ⟨x, (best_iff_least_error_of_strictAnti hanti hrange).mp hx, ?_⟩
  intro y hy
  exact hu y ((best_iff_least_error_of_strictAnti hanti hrange).mpr hy)

#print axioms best_is_local_max_positive
#print axioms derivative_or_bend_no_min
#print axioms F7d_best_in_open
#print axioms F7d_stationary_bend
#print axioms F7d_unique_best
#print axioms F7d_full_conclusion
#print axioms F7d_uniform_conclusion
#print axioms best_iff_least_error_of_strictAnti
#print axioms F7d_unique_least_error

end HorizonThreshold
