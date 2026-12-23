# Horizon F7d — Lean formalization, stage 3

## Verification

The stage-2 source was built as an importable module, then the new stage-3 file was checked with Lean 4.37.1 and Mathlib:

```sh
mkdir -p .lake/build/lib/lean/F7_audit/Copilot/F7d_stage2
lake env lean -o .lake/build/lib/lean/F7_audit/Copilot/F7d_stage2/F7dStage2.olean \
  F7_audit/Copilot/F7d_stage2/F7dStage2.lean
lake env lean F7_audit/Copilot/F7d_stage3/F7dStage3.lean
```

Both completed successfully. See [F7dStage2_import_build.log](./F7dStage2_import_build.log) and [F7dStage3.log](./F7dStage3.log) for the axiom reports.

## Results

- `local_min_max_implies_local_constancy` combines the local minimum and maximum inequalities into eventual equality with the constant value.
- `second_derivative_zero_of_local_min_max` differentiates that eventual equality: the derivative is eventually zero, so any `HasDerivAt (deriv f) d x` must have `d = 0`.
- `no_local_min_of_negative_second_derivative` uses Mathlib's `isLocalMax_of_deriv_deriv_neg`. With zero first derivative and continuity, a local minimum would also be a local maximum; local constancy would force the assumed negative second derivative to be zero, a contradiction. This removes the stage-2 Taylor-remainder assumption for this local-minimum exclusion, subject to the stated differentiability and continuity hypotheses.
- `local_strict_drop_of_no_local_min` proves the converse connection needed by the proof structure: if no interior point is a local minimum, every positive-radius neighborhood of it contains a point with strictly lower value.
- `unique_best_on_nested_bands` combines existence on a wider compact band with independent exclusion of global candidates outside a narrower band, then derives `NoValley` there and applies the existing uniqueness theorem.
- `unique_best_on_F7d_bands` specializes the intervals to `[2⁻³⁴, 1]` and `[11/128, 37/256]`, with anchor `3/32`.

All six new declarations report only `[propext, Classical.choice, Quot.sound]`. No new project axiom, `sorry`, or `admit` is used.

The exact-band theorem remains conditional on its continuity, outer-tail exclusion, narrow-band candidate-exclusion, and interior no-local-minimum hypotheses. This formalization does not prove that the F7d integral estimates or validated numerical checker establish those hypotheses for the physical objective. Earlier files were not modified.
