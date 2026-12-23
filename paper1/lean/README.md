# Formal verification scope

Existing archived verification:
- F6: six declarations in HorizonCovariance.lean and Spectral.lean, legacy sources and log included here.
- F7d original/existence and stages 1–3: archived conditional algebra/analysis/existence and uniqueness modules; the evidence map pins the original dependencies.
- Stage 4: F7dStage4.lean, nine declarations. Archived successful Lean 4.37.1/Mathlib build and prerequisite log; each uses only propext, Classical.choice, Quot.sound. The 34 declaration count in the paper includes overlapping stages, not 34 independent scientific proofs. The uniform result assumes the analytic and certified premises for every preparation. It does not check the spectral quadratures, rectangles, or Fock truncation.

ReviewV015.lean contains five scalar lemmas; the author successfully compiled
the original source in his WSL Mathlib project. The exact compilation log is
in verification_20261223/. The original toolchain and Mathlib commit must still
be recorded. The historical modules in verified/ are evidence copies, not a
standalone Lake package. For replay use the original dependency tree indicated
in EVIDENCE_MAP.md. The analytic Fourier transformations, uniform integrability,
phase geometry, IVT and numerical interval enclosures remain outside these
five formal lemmas.

## 23 December 2026 local verification update
The author ran the original ReviewV015.lean with Lean in the existing WSL Mathlib installation and reported EXIT=0. The untouched compilation log in verification_20261223 lists all five declarations with only propext, Classical.choice and Quot.sound; there is no sorryAx. The author subsequently reported EXIT=0 without warnings after removing the unused tactic, but the original clean-run log and exact toolchain metadata have not yet been provided. The cleaned source in verification_20261223 is a separate candidate with the same mathematical statements.
