# Horizon F7d/F7e Lean audit

## Environment and commands

The local toolchain is Lean 4.37.1 (`leanprover/lean4:v4.37.1`), with the project requiring Mathlib revision `v4.37.1`.

The submitted F7d file compiles directly:

```sh
lake env lean F7_audit/Horizon_F7d/ThresholdUnique.lean
```

To compile the added lemmas, the existing file was first emitted as an importable module, then the audit file was checked:

```sh
mkdir -p .lake/build/lib/lean/F7_audit/Horizon_F7d
lake env lean -o .lake/build/lib/lean/F7_audit/Horizon_F7d/ThresholdUnique.olean \
  F7_audit/Horizon_F7d/ThresholdUnique.lean
lake env lean F7_audit/Copilot/ExistenceUnique.lean
```

All commands completed with exit code 0. Logs are saved alongside this report.

## Formalized results

- `HorizonThreshold.no_pair` and `HorizonThreshold.unique_threshold` in the submitted F7d file compile. The uniqueness theorem is conditional: it assumes existence of a `Best` point, containment of every best point in `[L,R]`, continuity there, and `NoValley`.
- [ExistenceUnique.lean](./ExistenceUnique.lean) adds `exists_best_of_band`: continuity on a nonempty compact interval, positivity of its left endpoint, and a strict bound below the left-endpoint value outside the interval imply existence of a global best point over positive thresholds.
- It also adds `unique_best_of_band`: under those existence/tail hypotheses and `NoValley`, there is exactly one global best point.

These are abstract real-analysis/topology results. They do not formalize the physical objective or establish their analytic and numerical premises for the Horizon model.

## Axioms and limitations

`#print axioms` reports `[propext, Classical.choice, Quot.sound]` for all four checked theorems. No project-specific axiom was introduced, and neither `sorry` nor `admit` is used. `Classical.choice` is used by the compact-extrema/uniqueness results.

The F7d integral estimates, analytic continuation and derivative bounds, validated-arithmetic enclosure grid, subdivision checks, and their connection to the stated physical objective are **not** Lean-verified here. In particular, the facts corresponding to continuity, strict tail exclusion, and `NoValley` remain assumptions in the abstract theorems.

F7e has no Lean formalization in the supplied files. Its infrared asymptotic derivation, uniform error estimates, exceptional case, and numerical consistency calculation therefore remain **unverified by Lean**. `Horizon_F7e/check_ir.log` records numerical ratios; those are not a formal proof. No compile errors occurred in the submitted F7d Lean file, so no corrected copy was needed.
