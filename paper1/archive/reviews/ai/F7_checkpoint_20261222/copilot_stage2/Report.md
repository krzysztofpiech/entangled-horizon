# Horizon F7d — Lean formalization, stage 2

## Verification

Checked with the repository's Lean 4.37.1 toolchain and Mathlib:

```sh
lake env lean F7_audit/Copilot/F7d_stage2/F7dStage2.lean
```

Compilation succeeded. The output, including `#print axioms` for each theorem, is in [F7dStage2.log](./F7dStage2.log).

## Results

- `exists_best_of_band_at` generalizes compact-band attainment to a reference point `c ∈ [L,R]`. It assumes continuity on the band and that every admissible positive threshold outside the band is strictly below `f c`.
- `global_best_mem_of_better_outside` proves localization: if every positive point outside the band has some positive admissible point with a strictly larger value, every global `Best` point lies in the band.
- `no_valley_of_local_strict_drop` derives the project's `NoValley` condition from the ability to find a strictly lower value within every positive-radius neighborhood of every interior point.
- `no_local_min_of_nonzero_derivative` uses Mathlib's first-derivative necessary condition for a local minimum.
- `local_max_of_negative_second_derivative` uses Mathlib's second-derivative test: a negative second derivative and zero first derivative imply a local maximum. This Mathlib conclusion is non-strict.
- `no_local_min_of_negative_second_order_taylor` proves exclusion of a local minimum from an explicit second-order Taylor remainder bound with negative quadratic coefficient. The bound implies strict local decrease in every sufficiently small nonzero direction.
- `unique_best_from_stage2` combines compact-band attainment, exterior localization, the derived `NoValley` condition, and the original F7d uniqueness theorem.

All nine checked declarations report only `[propext, Classical.choice, Quot.sound]`. No project-specific axiom, `sorry`, or `admit` was added. The Taylor remainder estimate is an explicit hypothesis; this file does not derive it from `C²` regularity. Nor does it prove that the analytic or validated-numerics premises in the F7d proof establish the hypotheses used here for the physical objective.

The prior audit files were left unchanged.
