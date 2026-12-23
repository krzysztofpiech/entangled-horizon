# Horizon F7d — Lean stage 4

## Source and build

The candidate was fetched from the requested GitHub revision:

`https://raw.githubusercontent.com/krzysztofpiech/horizon-information/f8a727bc68b51bb62b8cf20ad2065dbcf4b089ef/reviews/ai/F7_checkpoint_20261222_Lean_stage4/F7dStage4.lean`

The four real-valued rational constants were marked `noncomputable` because Lean reports that real division depends on `Real.instDivInvMonoid`. Their values are unchanged. No theorem statement or premise was weakened.

The stage-2 and stage-3 modules were built as importable `.olean` files, then the stage-4 file was compiled using the repository's Lean 4.37.1 toolchain and Mathlib. The build outputs are in [prerequisite_build.log](./prerequisite_build.log) and [F7dStage4.log](./F7dStage4.log). The final stage-4 compilation completed with exit code 0.

## Verified declarations

All nine stage-4 theorems compile:

- `best_is_local_max_positive`
- `derivative_or_bend_no_min`
- `F7d_best_in_open`
- `F7d_stationary_bend`
- `F7d_unique_best`
- `F7d_full_conclusion`
- `F7d_uniform_conclusion`
- `best_iff_least_error_of_strictAnti`
- `F7d_unique_least_error`

`#print axioms` reports `[propext, Classical.choice, Quot.sound]` for each. No project-specific axiom, `sorry`, or `admit` was added.

## Scope

These are conditional formal results: `F7dPremises` and the strict-antitonicity/range hypotheses remain explicit inputs. This Lean file does not establish that the F7d validated-arithmetic computation proves those premises for the physical objective. The uniform theorem quantifies over every `u ∈ [0,1]` only if its premise supplies `F7dPremises (f u)` for every such `u`.
