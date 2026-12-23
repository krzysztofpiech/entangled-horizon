import F7_audit.Horizon_F7d.ThresholdUnique

namespace HorizonThreshold

theorem exists_best_of_band_at (f : ℝ → ℝ) (L R c : ℝ)
    (hL : 0 < L) (hLR : L ≤ R) (hc : c ∈ Set.Icc L R)
    (hcont : ContinuousOn f (Set.Icc L R))
    (htail : ∀ y : ℝ, 0 < y → y ∉ Set.Icc L R → f y < f c) :
    ∃ x, Best f x := by
  have hne : (Set.Icc L R).Nonempty := ⟨L, ⟨le_rfl, hLR⟩⟩
  obtain ⟨x, hx, hmax⟩ := isCompact_Icc.exists_isMaxOn hne hcont
  have hcmax : f c ≤ f x := hmax hc
  have hxpos : 0 < x := lt_of_lt_of_le hL hx.1
  refine ⟨x, ⟨hxpos, ?_⟩⟩
  intro y hypos
  by_cases hy : y ∈ Set.Icc L R
  · exact hmax hy
  · exact le_of_lt (lt_of_lt_of_le (htail y hypos hy) hcmax)

theorem global_best_mem_of_better_outside (f : ℝ → ℝ) (L R : ℝ)
    (hbetter : ∀ y : ℝ, 0 < y → y ∉ Set.Icc L R →
      ∃ z : ℝ, 0 < z ∧ f y < f z) :
    ∀ y, Best f y → y ∈ Set.Icc L R := by
  intro y hy
  by_contra hyout
  obtain ⟨z, hzpos, hless⟩ := hbetter y hy.1 hyout
  exact (not_lt_of_ge (hy.2 z hzpos)) hless

def LocalStrictDrop (f : ℝ → ℝ) (L R : ℝ) : Prop :=
  ∀ x : ℝ, L < x → x < R →
    ∀ ε : ℝ, 0 < ε →
      ∃ y : ℝ, |y - x| < ε ∧ f y < f x

theorem no_valley_of_local_strict_drop (f : ℝ → ℝ) (L R : ℝ)
    (hdrop : LocalStrictDrop f L R) : NoValley f L R := by
  intro a b x hLa hRb hax hxb
  have hxL : L < x := lt_of_le_of_lt hLa hax
  have hxR : x < R := lt_of_lt_of_le hxb hRb
  let ε := min (x - a) (b - x)
  have hε : 0 < ε := lt_min (by linarith) (by linarith)
  obtain ⟨y, hyclose, hdropxy⟩ := hdrop x hxL hxR ε hε
  have hbounds := abs_lt.mp hyclose
  have hya : a < y := by
    dsimp [ε] at hbounds
    have hεa := min_le_left (x - a) (b - x)
    linarith
  have hyb : y < b := by
    dsimp [ε] at hbounds
    have hεb := min_le_right (x - a) (b - x)
    linarith
  exact ⟨y, ⟨le_of_lt hya, le_of_lt hyb⟩, hdropxy⟩

theorem no_local_min_of_nonzero_derivative {f : ℝ → ℝ} {x d : ℝ}
    (hd : HasDerivAt f d x) (hdne : d ≠ 0) : ¬ IsLocalMin f x := by
  intro hmin
  exact hdne (hmin.hasDerivAt_eq_zero hd)

theorem local_max_of_negative_second_derivative {f : ℝ → ℝ} {x : ℝ}
    (hsecond : deriv (deriv f) x < 0) (hfirst : deriv f x = 0)
    (hcont : ContinuousAt f x) : IsLocalMax f x :=
  isLocalMax_of_deriv_deriv_neg hsecond hfirst hcont

theorem local_drop_of_negative_quadratic_remainder {f : ℝ → ℝ} {x d : ℝ}
    (hd : d < 0)
    (htaylor : ∃ ε : ℝ, 0 < ε ∧
      ∀ h : ℝ, 0 < |h| → |h| < ε →
        |(f (x + h) - f x) - (d / 2) * h ^ 2| <
          (-d / 4) * h ^ 2) :
    ∃ ε : ℝ, 0 < ε ∧
      ∀ h : ℝ, 0 < |h| → |h| < ε → f (x + h) < f x := by
  obtain ⟨ε, hε, htaylor⟩ := htaylor
  refine ⟨ε, hε, ?_⟩
  intro h hne hsmall
  have hsq : 0 < h ^ 2 := sq_pos_of_ne_zero (abs_pos.mp hne)
  have hrem := abs_lt.mp (htaylor h hne hsmall)
  have hremUpper : (f (x + h) - f x) - (d / 2) * h ^ 2 <
      (-d / 4) * h ^ 2 := by
    exact hrem.2
  have hval : f (x + h) - f x < 0 := by
    calc
      f (x + h) - f x =
          ((f (x + h) - f x) -
            (d / 2) * h ^ 2) + (d / 2) * h ^ 2 := by ring
      _ < (-d / 4) * h ^ 2 + (d / 2) * h ^ 2 :=
        by linarith [hremUpper]
      _ = (d / 4) * h ^ 2 := by ring
      _ < 0 := mul_neg_of_neg_of_pos (div_neg_of_neg_of_pos hd (by norm_num)) hsq
  linarith

theorem local_drop_of_negative_second_order_taylor {f : ℝ → ℝ} {x : ℝ}
    (hsecond : deriv (deriv f) x < 0) (hfirst : deriv f x = 0)
    (htaylor : ∃ ε : ℝ, 0 < ε ∧
      ∀ h : ℝ, 0 < |h| → |h| < ε →
        |(f (x + h) - f x - deriv f x * h) -
          (deriv (deriv f) x / 2) * h ^ 2| <
            (-deriv (deriv f) x / 4) * h ^ 2) :
    ∃ ε : ℝ, 0 < ε ∧
      ∀ h : ℝ, 0 < |h| → |h| < ε → f (x + h) < f x := by
  obtain ⟨ε, hε, htaylor⟩ := htaylor
  refine local_drop_of_negative_quadratic_remainder hsecond ⟨ε, hε, ?_⟩
  intro h hne hsmall
  simpa [hfirst] using htaylor h hne hsmall

theorem no_local_min_of_negative_second_order_taylor {f : ℝ → ℝ} {x : ℝ}
    (hsecond : deriv (deriv f) x < 0) (hfirst : deriv f x = 0)
    (htaylor : ∃ ε : ℝ, 0 < ε ∧
      ∀ h : ℝ, 0 < |h| → |h| < ε →
        |(f (x + h) - f x - deriv f x * h) -
          (deriv (deriv f) x / 2) * h ^ 2| <
            (-deriv (deriv f) x / 4) * h ^ 2) :
    ¬ IsLocalMin f x := by
  intro hmin
  obtain ⟨ε, hε, hdrop⟩ :=
    local_drop_of_negative_second_order_taylor hsecond hfirst htaylor
  obtain ⟨δ, hδ, hnear⟩ := Metric.eventually_nhds_iff.mp hmin
  let h := min (δ / 2) (ε / 2)
  have hh : 0 < h := lt_min (by positivity) (by positivity)
  have hδ' : h < δ := by
    dsimp [h]
    exact lt_of_le_of_lt (min_le_left _ _) (by linarith)
  have hε' : h < ε := by
    dsimp [h]
    exact lt_of_le_of_lt (min_le_right _ _) (by linarith)
  have hmem : dist (x + h) x < δ := by
    have hsub : (x + h) - x = h := by ring
    rw [Real.dist_eq, hsub, abs_of_pos hh]
    exact hδ'
  have hminxy : f x ≤ f (x + h) := hnear hmem
  have hdropxy : f (x + h) < f x := hdrop h (abs_pos.mpr (ne_of_gt hh)) (by
    rw [abs_of_pos hh]
    exact hε')
  exact (not_lt_of_ge hminxy) hdropxy

theorem unique_best_from_stage2 (f : ℝ → ℝ) (L R c : ℝ)
    (hL : 0 < L) (hLR : L ≤ R) (hc : c ∈ Set.Icc L R)
    (hcont : ContinuousOn f (Set.Icc L R))
    (htail : ∀ y : ℝ, 0 < y → y ∉ Set.Icc L R → f y < f c)
    (hdrop : LocalStrictDrop f L R) :
    ∃! x, Best f x := by
  obtain ⟨x, hx⟩ := exists_best_of_band_at f L R c hL hLR hc hcont htail
  have hcpos : 0 < c := lt_of_lt_of_le hL hc.1
  have hbetter : ∀ y : ℝ, 0 < y → y ∉ Set.Icc L R →
      ∃ z : ℝ, 0 < z ∧ f y < f z := by
    intro y hypos hyout
    exact ⟨c, hcpos, htail y hypos hyout⟩
  have hloc := global_best_mem_of_better_outside f L R hbetter
  have hv := no_valley_of_local_strict_drop f L R hdrop
  exact unique_threshold f L R hcont ⟨x, hx⟩ hloc hv

#print axioms exists_best_of_band_at
#print axioms global_best_mem_of_better_outside
#print axioms no_valley_of_local_strict_drop
#print axioms no_local_min_of_nonzero_derivative
#print axioms local_max_of_negative_second_derivative
#print axioms local_drop_of_negative_quadratic_remainder
#print axioms local_drop_of_negative_second_order_taylor
#print axioms no_local_min_of_negative_second_order_taylor
#print axioms unique_best_from_stage2

end HorizonThreshold
