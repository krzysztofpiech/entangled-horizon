# Lean 4 verification — 23 December 2026

The author ran `lake env lean ReviewV015.lean` inside the existing HorizonLean Mathlib project on WSL Ubuntu 24.04 and reported EXIT=0. The attached log is preserved byte for byte (SHA-256 3571110e7c7477d353c9a4a3949340ab86ca90c4ff910dac2b4ca72063b4f6a8).

The source was downloaded from the frozen consultation revision, commit f7557dfd0df2a5c724180ca6a0409906ed8e7d69, reviews/ai/Paper1_v016_consultation_20261223/lean/ReviewV015.lean (Git blob ada3c87eba06c0f263dcceac7ddca1b71ce8bf92). Source hash on the author's machine and exact toolchain/Mathlib versions have not yet been separately reported for this run.

All five declarations report only propext, Classical.choice and Quot.sound; no sorryAx. The three warnings refer to a redundant tactic in normalized_det (line 32), not an unfinished proof. This verifies the five stated scalar/algebraic lemmas, not the complete analytic phase proof or any interval computation.
