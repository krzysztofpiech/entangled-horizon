# Algebraic verification

Reported by the author in the existing HorizonLean WSL project, with Lean and Mathlib 4.37.1. The source here is the supplied draft, with no reported edits. The transcript below is author-provided. No second compiler run or local file hash from WSL was available in the drafting environment.

Run in a project with Mathlib 4.37.1 installed.

```
lake env lean HorizonCovariance.lean
'HorizonCovariance.squeeze_entry' depends on axioms: [propext, Classical.choice, Quot.sound]
'HorizonCovariance.phase_pi' depends on axioms: [propext, Classical.choice, Quot.sound]
'HorizonCovariance.equality_iff' depends on axioms: [propext, Classical.choice, Quot.sound]
'HorizonCovariance.matrix_equality_iff' depends on axioms: [propext, Classical.choice, Quot.sound]
```

The formalization assumes the real row representation of the squeezing map. It proves its polynomial expansion, a sign flip identity, and scalar and matrix equivalence criteria. It does not construct quantum fields, prove the operator convention, compare versions of the cited paper or verify the numerical optimization.
