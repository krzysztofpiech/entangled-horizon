import F7_audit.Horizon_F7d.ThresholdUnique

namespace HorizonThreshold

theorem exists_best_of_band (f : ℝ → ℝ) (L R : ℝ)
    (hL : 0 < L) (hLR : L ≤ R)
    (hc : ContinuousOn f (Set.Icc L R))
    (htail : ∀ y : ℝ, 0 < y → y ∉ Set.Icc L R → f y < f L) :
    ∃ x, Best f x := by
  have hne : (Set.Icc L R).Nonempty := ⟨L, ⟨le_rfl, hLR⟩⟩
  obtain ⟨x, hx, hmax⟩ := isCompact_Icc.exists_isMaxOn hne hc
  have hLmax : f L ≤ f x := hmax ⟨le_rfl, hLR⟩
  have hxpos : 0 < x := lt_of_lt_of_le hL hx.1
  refine ⟨x, ⟨hxpos, ?_⟩⟩
  intro y hypos
  by_cases hy : y ∈ Set.Icc L R
  · exact hmax hy
  · exact le_of_lt (lt_of_lt_of_le (htail y hypos hy) hLmax)

theorem unique_best_of_band (f : ℝ → ℝ) (L R : ℝ)
    (hL : 0 < L) (hLR : L ≤ R)
    (hc : ContinuousOn f (Set.Icc L R))
    (htail : ∀ y : ℝ, 0 < y → y ∉ Set.Icc L R → f y < f L)
    (hv : NoValley f L R) :
    ∃! x, Best f x := by
  obtain ⟨x, hx⟩ := exists_best_of_band f L R hL hLR hc htail
  have hloc : ∀ y, Best f y → y ∈ Set.Icc L R := by
    intro y hy
    by_contra hyout
    have htail' : f y < f L := htail y hy.1 hyout
    have hLmax : f L ≤ f x := hx.2 L hL
    have hxy : f x ≤ f y := hy.2 x hx.1
    exact (not_lt_of_ge hxy) (lt_of_lt_of_le htail' hLmax)
  exact unique_threshold f L R hc ⟨x, hx⟩ hloc hv

#print axioms exists_best_of_band
#print axioms unique_best_of_band

end HorizonThreshold
