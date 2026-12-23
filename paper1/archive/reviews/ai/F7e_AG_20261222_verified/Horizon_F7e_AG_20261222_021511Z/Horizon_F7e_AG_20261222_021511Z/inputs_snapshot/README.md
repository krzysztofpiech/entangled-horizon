# F7d Lean stage 4 candidate — 22 December 2026

**Not compiled here.** Lean/Mathlib is not installed in the current ChatGPT
execution environment. Stage 4 is a new draft module extending the previously
reported successful stage 3. It is intentionally separate from the frozen
manuscript and earlier proofs.

The nine candidate declarations join the previous lemmas to the actual shape
of the interval certificate: continuity on [2^-34,1], exclusion of tails
relative to the anchor 3/32, either lower value than anchor or nonzero first
derivative outside the **open** narrow band (including its two endpoints),
and the pointwise alternative nonzero first derivative or negative second
derivative within that band.

The resulting statement assumes those premises and targets global existence
and uniqueness among positive q, strict localization to (11/128,37/256),
stationarity, negative curvature, and a quantified result for every real
u in [0,1]. It also includes transfer of unique maximum to unique minimum
error via a strictly decreasing function on the objective range (0,1).
The strict monotonicity of the concrete Bayes formula, the integral estimates,
simple top singular value, and interval covering certificate are **not**
proved in this module. The CAP audit independently covers them mathematically
or computationally as specified in its report; end-to-end Lean does not.

## Local verification request to Copilot

From /home/krzys/research/HorizonLean, save this file as
F7_audit/Copilot/F7d_stage4/F7dStage4.lean. Ensure that the module imports
for stage 2 and stage 3 have .olean files in their matching .lake/build/lib/lean
module paths; if necessary, compile stage 3 with:

    mkdir -p .lake/build/lib/lean/F7_audit/Copilot/F7d_stage3
    lake env lean -o .lake/build/lib/lean/F7_audit/Copilot/F7d_stage3/F7dStage3.olean F7_audit/Copilot/F7d_stage3/F7dStage3.lean

Then run:

    set -o pipefail
    lake env lean F7_audit/Copilot/F7d_stage4/F7dStage4.lean 2>&1 | tee F7_audit/Copilot/F7d_stage4/F7dStage4.log

Please resolve any Lean/Mathlib API or elaboration errors without weakening
the mathematical premises or conclusions, using sorry/admit, or adding axioms.
Check all nine #print axioms results, retain exact exit status, and write
a short Report.md covering the formalized and nonformalized parts. Do not edit
earlier stages or other files. ZIP the stage-4 folder with SHA256SUMS,
and provide the ZIP via the usual Downloads path.
