# Stage 4 verification of supplied artifacts (22 December 2026)

The user supplied the original Copilot ZIP. All four entries listed in its
internal SHA256SUMS pass. The sole diff from the previously archived draft
is adding noncomputable to the four real constants F7dL, F7dR, F7dWideL,
F7dAnchor. Their values, nine theorem statements and proofs are identical.
The supplied final compilation log reports all nine theorems depending on
only propext, Classical.choice, Quot.sound. The prerequisite log reports
the previous stage 2 and stage 3 axioms. The report states successful exit
code 0 in Lean 4.37.1. We checked the files and logs, not a local rerun of Lean.

This achieves formal conditional global uniqueness, strict localization to
the open band and negative curvature and stationarity, plus the abstract
transfer to a strictly decreasing Bayes error objective and quantification
over all u in [0,1]. It is not an end-to-end formalization of the F7d CAP:
its analytic integrals, analytic bounds, interval certificate premises
and objective-specific monotonicity remain explicit assumptions.
The 34 total refers to 6 F6, 2 original F7d, 2 existence, 9 stage 2,
6 stage 3, 9 stage 4, not 34 independent mathematical results.
