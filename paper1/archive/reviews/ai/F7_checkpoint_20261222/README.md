# Horizon — F7 research checkpoint (2026-12-22)

Archived research material. Frozen manuscript v0.9 is unchanged.

## Packages
- Horizon_F7a.zip: independent audit input and reference package for selected modes, Fock errors and spatial localization. Swarm reported PASS; its raw audit directory has not yet been received.
- Horizon_F7b.zip: analytic reduction at fixed threshold and numerical checks.
- Horizon_F7c.zip: analytic attainment argument and computer-assisted uniqueness for 15 preparations.
- Horizon_F7d.zip: continuum candidate for sharp edges, N=6, Lambda_M L=0.5, s=3, a_p L >= 1. Both C++ (2,139,904 terminal rectangles) and Arb (2,156,063) completed. The coefficient enclosures are shared. Independent audit pending.
- Horizon_F7e.zip: analytic infrared asymptote, numerical consistency check and preliminary literature update. Independent audit pending.
- copilot_stage1/ and copilot_stage2/: exact submitted Lean source files, reports and compiler outputs from the local Lean 4.37.1/Mathlib environment. The original ThresholdUnique.lean is supplied in Horizon_F7d.zip and copied in copilot_stage1/ for inspection.

## Formal verification scope
The supplied logs record two original F7d, two additional stage-1 and nine additional stage-2 checked theorems (13 in F7d, plus six from F6). All reported only propext, Classical.choice and Quot.sound. Source inspection confirms no proof placeholders or extra axioms in these files. Compilation was performed on the user's WSL host, not repeated in this archival environment.

The stage-2 lemmas separately support compact attainment with interior anchor, exterior localization, strict local decrease implying NoValley, and derivative-based exclusion of a local minimum. Two gaps remain before they exactly match F7d:
1. The combined unique_best_from_stage2 uses the same interval for attainment, localization and NoValley and assumes all points outside it have smaller value than the anchor. F7d uses a wide compact band [2^-34, 1] for attainment, and a narrow band [11/128, 37/256] for uniqueness, with exterior exclusion also possible by nonzero first derivative. Compose the separate lemmas with nested intervals and an independent exterior-better hypothesis.
2. The second-derivative test with stationary first derivative needs a strict local drop (or the exclusion of local minimum). Existing source proves this given a Taylor remainder estimate. An alternative is to combine the Mathlib non-strict local maximum with a hypothetical local minimum: then f is locally constant, so deriv f is locally zero and deriv (deriv f) x = 0, contradicting negative second derivative. Formalize this bridge, and local non-minimum implying LocalStrictDrop.

No analytic integral, interval-grid, physical-model or F7e asymptotic premise has been formally established in Lean by this round. The numerical and theoretical results are research candidates undergoing audit. Do not equate 19 checked mathematical statements (including F6) with a fully verified physical theorem.
