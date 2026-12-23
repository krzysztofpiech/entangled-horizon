import Mathlib
import F7_audit.Copilot.F7d_stage2.F7dStage2

namespace HorizonThreshold

theorem local_min_max_implies_local_constancy {f : ℝ → ℝ} {x : ℝ}
    (hmin : IsLocalMin f x) (hmax : IsLocalMax f x) :
    f =ᶠ[nhds x] fun _ => f x := by
  filter_upwards [hmin, hmax] with y hymin hymax
  exact le_antisymm hymax hymin

theorem second_derivative_zero_of_local_min_max {f : ℝ → ℝ} {x d : ℝ}
    (hmin : IsLocalMin f x) (hmax : IsLocalMax f x)
    (hsecond : HasDerivAt (deriv f) d x) : d = 0 := by
  have hflat := local_min_max_implies_local_constancy hmin hmax
  have hderiv : deriv f =ᶠ[nhds x] fun _ : ℝ => (0 : ℝ) := by
    simpa only [deriv_const'] using hflat.deriv
  have hsecondZero : HasDerivAt (fun _ : ℝ => (0 : ℝ)) d x :=
    hsecond.congr_of_eventuallyEq hderiv.symm
  exact hsecondZero.unique (hasDerivAt_const x (0 : ℝ))

theorem no_local_min_of_negative_second_derivative {f : ℝ → ℝ} {x d : ℝ}
    (hmin : IsLocalMin f x) (hfirst : deriv f x = 0)
    (hcont : ContinuousAt f x)
    (hsecond : HasDerivAt (deriv f) d x) (hd : d < 0) :
    False := by
  have hderivValue := hsecond.deriv
  have hsecondNeg : deriv (deriv f) x < 0 := by
    rw [hderivValue]
    exact hd
  have hmax : IsLocalMax f x :=
    isLocalMax_of_deriv_deriv_neg hsecondNeg hfirst hcont
  have hzero := second_derivative_zero_of_local_min_max hmin hmax hsecond
  exact (ne_of_lt hd) hzero

theorem local_strict_drop_of_no_local_min {f : ℝ → ℝ} {L R : ℝ}
    (hnoMin : ∀ x : ℝ, L < x → x < R → ¬ IsLocalMin f x) :
    LocalStrictDrop f L R := by
  intro x hxL hxR ε hε
  by_contra hnoDrop
  have hmin : IsLocalMin f x := by
    change ∀ᶠ y in nhds x, f x ≤ f y
    rw [Metric.eventually_nhds_iff]
    refine ⟨ε, hε, ?_⟩
    intro y hy
    by_contra hnotle
    have hdrop : f y < f x := lt_of_not_ge hnotle
    have hdist : |y - x| < ε := by
      simpa [Real.dist_eq] using hy
    exact (hnoDrop ⟨y, hdist, hdrop⟩).elim
  exact hnoMin x hxL hxR hmin

theorem unique_best_on_nested_bands (f : ℝ → ℝ)
    (Lwide Rwide c Lnarrow Rnarrow : ℝ)
    (hLwide : 0 < Lwide) (hRwide : Lwide ≤ Rwide)
    (hc : c ∈ Set.Icc Lwide Rwide)
    (hnested : Set.Icc Lnarrow Rnarrow ⊆ Set.Icc Lwide Rwide)
    (hcont : ContinuousOn f (Set.Icc Lwide Rwide))
    (htail : ∀ y : ℝ, 0 < y → y ∉ Set.Icc Lwide Rwide → f y < f c)
    (hbetter : ∀ y : ℝ, 0 < y → y ∉ Set.Icc Lnarrow Rnarrow →
      ∃ z : ℝ, 0 < z ∧ f y < f z)
    (hnoMin : ∀ x : ℝ, Lnarrow < x → x < Rnarrow → ¬ IsLocalMin f x) :
    ∃! x, Best f x := by
  obtain ⟨x, hx⟩ := exists_best_of_band_at
    f Lwide Rwide c hLwide hRwide hc hcont htail
  have hcontNarrow : ContinuousOn f (Set.Icc Lnarrow Rnarrow) :=
    hcont.mono hnested
  have hloc := global_best_mem_of_better_outside f Lnarrow Rnarrow hbetter
  have hdrop := local_strict_drop_of_no_local_min hnoMin
  have hvalley := no_valley_of_local_strict_drop f Lnarrow Rnarrow hdrop
  exact unique_threshold f Lnarrow Rnarrow hcontNarrow ⟨x, hx⟩ hloc hvalley

theorem unique_best_on_F7d_bands (f : ℝ → ℝ)
    (hcont : ContinuousOn f (Set.Icc ((1 : ℝ) / 2 ^ 34) 1))
    (htail : ∀ y : ℝ, 0 < y →
      y ∉ Set.Icc ((1 : ℝ) / 2 ^ 34) 1 → f y < f (3 / 32))
    (hbetter : ∀ y : ℝ, 0 < y →
      y ∉ Set.Icc (11 / 128 : ℝ) (37 / 256 : ℝ) →
        ∃ z : ℝ, 0 < z ∧ f y < f z)
    (hnoMin : ∀ x : ℝ, (11 / 128 : ℝ) < x → x < 37 / 256 →
      ¬ IsLocalMin f x) :
    ∃! x, Best f x := by
  apply unique_best_on_nested_bands f
    ((1 : ℝ) / 2 ^ 34) 1 (3 / 32) (11 / 128) (37 / 256)
  · norm_num
  · norm_num
  · norm_num [Set.mem_Icc]
  · intro x hx
    constructor
    · exact le_trans (by norm_num) hx.1
    · exact le_trans hx.2 (by norm_num)
  · exact hcont
  · exact htail
  · exact hbetter
  · exact hnoMin

#print axioms local_min_max_implies_local_constancy
#print axioms second_derivative_zero_of_local_min_max
#print axioms no_local_min_of_negative_second_derivative
#print axioms local_strict_drop_of_no_local_min
#print axioms unique_best_on_nested_bands
#print axioms unique_best_on_F7d_bands

end HorizonThreshold
