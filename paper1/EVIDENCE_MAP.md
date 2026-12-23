# Evidence map — Paper 1 version 1.0.1 (23 December 2026)

> Public edition. Links point to copies in `archive/`. A link to `PROVENANCE.txt` marks an earlier draft or note
> that is not included. Statements about pending deposits describe the date of each section.
>
> The manuscript in this folder is version 1.0.8. It differs from version 1.0.1 only in the AI Use Disclosure and in
> Ref. [15], which now cites the Zenodo record. All theorems, equations, tables and figures are unchanged.

## Version 1.0.1 release update

Reviewer C ran the full corrected script with python-flint 0.9.0. PASS.
The reported upper-bound ball is [0.225071591802386 +/- 4.23e-16].
Thus P_H <= 0.225071591802386423 < 0.225071591802387.
See evidence/witness_correction/witness_replay.log.
Reviewer C also checked the bracket and budgets (evidence/bracket_and_budgets.log).

The original v0.17 evidence index follows. Its historical statements describe
that revision; the following update takes precedence.

- Astra's independent audit verified the primary binary64 threshold replay
  (2,139,904 terminal rectangles, all 16 result rows equal to the original),
  independently isolated the phase roots, enclosed the exact dyadic bracket,
  verified the exterior exclusion and both exact witnesses. See the accompanying
  independent audit records and threshold/BOUNDS.md. The proof budget
  and exact bracket are summarized in Appendix C.
- The older auxiliary witness used a defective quadrature envelope. The
  corrected version and precise cutoff are in evidence/witness_correction/;
  Astra's actual successful rerun and independent interval witness checks are
  archived separately. No historical file was silently overwritten.
- The F8a corrected cover has accepted 1939 of 2048 initial rectangles. The
  repaired subtree and regression checks do not certify the other roots.
  Keep the threshold-separation comparison conditional.
- evidence/ERRATA.md corrects three transcriptions in the historical reports.
- The original ReviewV015.lean five-lemma check has an author-supplied successful
  log. The author also reported a warning-free clean build; its exact log and
  environment manifest remain to be collected.
- This folder is the curated public archive. No publisher PDF is included.
- The present plotting program regenerates figures from the unchanged numerical
  CSV data; Fig. 5 uses recorded finite-threshold markers without a connecting
  curve. The current build log replaces the old log, which is preserved as an
  explicitly historical record.

## Historical dependency index (v0.17)


This is the audit index for the manuscript, not a certificate issued by the index itself. All repository paths in the table are relative to the **pinned [base snapshot a09f59c](PROVENANCE.txt)** unless a different commit is specified. The consultation ZIP contains the manuscript, five figures, numerical data, plotting scripts, selected evidence excerpts and Lean records. It carries forward the verified data and small evidence records from the [frozen v0.15 package](PROVENANCE.txt). Obtain full-sized certificates and their original manifests from the linked repository paths; preserve the original relative paths and dependencies.

| Claim / location | Primary evidence and dependencies | Scope of confirmation |
|---|---|---|
| Covariance/sign, T1, App.A/B | [Frozen v0.9 archive](archive/reviews/ai/Horizon-Paper1-v09), analytical equations and Lean F6; the publisher's article Eq.(13), DOI 10.1103/1mch-w3zx | Analytic proof in article. Paid publisher PDF inspected earlier, not distributed. |
| T2, App.C, infrared and ultraviolet exclusion, derivative cover for continuum | [F7 checkpoint](archive/reviews/ai/F7_checkpoint_20261222), Horizon_F7d.zip (SHA256 c530bfca810b9b3e1f9fb6804e8e338c319e44ebd2b778c6178677d345b0b53e); PROOF.md, cover.cpp, arb_cover.py, generator, GRID.sha256, fast.csv, arb_result.json, all source/leaf records in archive. [AG audit](archive/reviews/ai/F7_checkpoint_20261222_AG_Meta_Qwen) | Both covers: 2,139,904 binary64 and 2,156,063 Arb leaves; algebraic C++ checker, shared spectral grid SHA256 f030b2ac258629bd4251e24f53245c8b0e10e5607df802112317729cc30d6667. AG independently regenerated grid bit-for-bit, reran both covers, audited bounds and sampled independent mpmath integrals. This is not a second full independent spectral-enclosure construction. Minimum UV-anchor separation ≥1.880e−3. |
| a=1 bracket and sample optima | [F7c archive](archive/reviews/ai/F7_checkpoint_20261222/Horizon_F7c.zip), SHA256 3384dfb65278f14b258bee701ee69232505359981e0c126e8cebde6de5e1f5ee, PROOF.md, certify.py, higher/proof_1.0.json (copy in v0.15 package) | Left and right derivative signs, enclosed bracket contained in Q_h. F7c alone is not the continuum theorem. The markers illustrate individual preparation results. |
| T3, App.D phase zeros and uniform crossover | [Corrected phase checkpoint](archive/reviews/ai/F7_checkpoint_20261222_phase_correction), [uniform crossover](archive/reviews/ai/F7_checkpoint_20261222_Lean_stage4/F7e_uniform_crossover.md), [root isolator](archive/reviews/ai/F7_checkpoint_20261222_AG_Meta_Qwen/certify_phase_zeros.py) and its .log, [independent F7e AG audit](archive/reviews/ai/F7e_AG_20261222_verified) | Original F7e checkpoint before phase correction is superseded. v0.15 new analytic count and norm lower bound; the Arb isolation, 56 sign-definite complements, and independent mpmath root/residue audit remain independent support. No second full root-isolation replay in this revision. |
| Eq.(21), exact sharper witness F8f, App.E | [F8f archive, commit 12b530e](archive/reviews/ai/F8f_interpolation_20261222), check_witness.py, witness_result.json, check_witness.log, F7c_dependencies.sha256, SHA256SUMS; [Kimi audit](archive/reviews/ai/F8f_Kimi_verified_v2_20261222) | Interval dual test, Gram defect and spectral enclosures; P_H upper ball 0.22507159180236305942 ±4.21e−21. Different exact rational coordinates from the F8a witness. No need for the F8a slab checker to bound this witness. |
| Prop.4, App.F exterior strips | [F8g, commit df0b6e79](archive/reviews/ai/F8g_qdomain_20261222), F8g_proof.md, q_screen.py/log/leaves.json, IR_replay_result.json, IR_topology.gz, replay_strip.py, SHA256SUMS; [Kimi replay report](archive/reviews/ai/Paper1_v011_working_20261222/audit_F8g/F8g_Kimi_report.md) | Analytic tails, 44 IR + 40 UV complete screen leaves, three full strips adjacent to IR screen. Lower bounds 0.2250896581718377, 0.2250822666783216, 0.22508007435160029. The smallest strip margin >7.43516e−8 over 0.22508. Inherited F7c spectral budgets, earlier F8a analytic tail bounds and F8f matrix remainder method; the full replay is F8g's record, not the 391-panel historical screen. Not the global minimum. |
| F8a R0 slab, auxiliary rational witness, §VI/App.F.1 | [Historic v0.12 review package](archive/reviews/ai/Paper1_v012_working_20261222/Horizon-v012-review), SHA256 35256dc7ccc7533c3fad2b5258c34240dd18594674ceaa88c6f1ccb0f5cd7938, evidence/certify_qh_slab.cpp, qh_slab_cert.log, prep_qh_slab.py, certify_witness.py, fixed.py, witness_certificate.json, verify_step3_arb.py/log. [Original and later review register](archive/reviews/paper1/final_review_20261222) | Historical 801,960 leaves, min LB 0.225080003664, 0 unresolved reported; R0 padding libm and arithmetic/nonfinite concerns make the slab result conditional. Sampled log not complete topology; four Arb point checks only. F8a witness at (.09076152,.96120362,2.22318687), upper <0.225071591802387, independently reproduced by Kimi; not F8f. Historic witness uses F7c budgets; see primary code for constants. |
| Improved slab checker, F8a R2 | [Frozen R2 code and reports](archive/reviews/paper1/final_review_20261222/F8a_R2); [checkpoint version](archive/reviews/paper1/final_review_20261222/F8a_R2); [integrated working copy](archive/reviews/paper1/final_review_20261222/F8a_R2_checkpoint); [independent integration audit](archive/reviews/paper1/final_review_20261222/F8a_R2_integration) and [checkpoint audit](archive/reviews/paper1/final_review_20261222/F8a_R2_checkpoint_integration) | C++ SHA256 9ebf390d1ae9dc4b92e4ea72bcae09ca8b2ab04769d367f84b86b34db96911f6, bits SHA256 3801a10e56cfb6269a10618ec1ead0b8ba6463c17a51ed909303bdd41de5e759; interval trigonometry, outward accumulators, finite guards, MXCSR, stabilized BBP, leaf topology/checkpoint tests. 41 checkpoint tests and regressions recorded; full replay outstanding. Neither a full R2 minimum nor a claim of a final certificate can be inferred from these tests. |
| Lean | [F7 stages 1–2 and manifests](archive/reviews/ai/F7_checkpoint_20261222), [stage 3](archive/reviews/ai/F7_checkpoint_20261222_phase_correction/copilot_stage3), [stage4](archive/reviews/ai/F7_checkpoint_20261222_Lean_stage4); see lean/README.md and copied logs in v0.15 | Existing builds conditional on explicit assumptions for T2. Five new scalar lemmas compiled successfully on the author’s WSL Mathlib installation; see the linked log below. |
| Legacy tables and plots, App.G | v0.9 ZIP above, order_check.py, candidates.csv, prep.csv, stress.csv, stressM.csv; v0.14 data unchanged; v0.15 short recheck logs | 268 probability comparisons max 5.728750807065808e−14, adequate report 5.8e−14; this is sensitivity, not a rigorous quadrature error. SRC A old and recomputed homodyne value both round to 0.141363. |
| Literature | [F9.4](PROVENANCE.txt), plus Beigi and Rahimi-Keshari PRA 108 062419 (2023), doi:10.1103/PhysRevA.108.062419, Eq.(47) of arXiv:2303.07155 | Scope and provenance, not validation of the present theorems. |

## Dependency structure

```
analytic mode, Parseval, covariance → T1
T1 + F7c analytic spectral budgets → F7d spectral grid → two F7d covers → T2
                                  ↘ F7c bracket → Q_h
F7c budgets → corrected F7e Arb localization → root brackets
T1 + corrected IR expansion + analytic phase count (v0.15) → T3
F7e independent spectral evaluation → residue / root cross-check
F7c budgets → F8f dual witness
F7c budgets + F8a analytic tails + F8f remainder method + F8g interval fidelity bounds → exterior strips (Prop.4)
F7c bracket + F8a input enclosures → F8a R0 or R2 slab
separate F8a rational witness + slab bound → conditional separation
T2 analytic/topological implications → Lean conditional modules
```

The witness and exterior-region certificates retain their own dependencies and do not require the global 3D scan or the completed R2 slab. R2's formal arithmetic conditions (target-platform rounding, compiled code, finite values) and physical input enclosures are part of the proof obligations. A complete topology file alone does not establish the numerical value at every leaf. The primary evidence for the narrow margins is the outward data and all inherited quadrature/roundoff/tail allowances, not the radius of a final displayed ball alone. A complete independent replay and eventual DOI-bearing deposit remain necessary for the submission-stage assessment. No paid publisher file appears in this package.

## Consultation revision 0.16 — status update (2026-12-23)

The source of the preceding revision and the full historical detail remain frozen in [v0.15](PROVENANCE.txt). This index accompanies the consultation draft, not a submission-ready archival deposit.

* Theorem 2: the uniformly strict anchor bound at q=3/32 is >0.1 (F7d PROOF.md and both checkers). The 1.880e-3 value is the UV exclusion margin. The stronger analytic lower bound |F_u(0)|/K_H>1.5 proved in Appendix D.1 of v0.15 replaces the older bound >1.20122 in the presentation of Appendix C; the original certified thresholds and inputs are unchanged.
* Theorem 3: the bar over F_u(0)^2 in the LaTeX source is intentional. The same conjugation appears in Eq. (9). The IR estimate is 0.05^2/(200q) = 0.0025/(200q). The extraction-based objections in the Meta review do not correspond to the typeset source. Figure 5 source data: the column X represents Re(c1); the first diagonal element of N in the stated root basis is 2X (the exact relation is in the v0.15 source/data).
* Lean: see lean/README.md. The five new scalar lemmas passed local Lean compilation (reported EXIT=0; archived original log lists only propext, Classical.choice, Quot.sound). The author also reports EXIT=0 without warnings after removing the unused final tactic. The original verified source is preserved; the exact cleaned-run log and toolchain metadata have not been independently captured. Existing conditional Lean builds remain separate from the numerical certificates. See the v0.15 source and archived logs for the nine conditional stage-4 declarations.
* F8a R2 session 1: [frozen report and 1939 checkpoints](archive/reviews/paper1/final_review_20261222/F8a_R2_replay_AG_session01). Completed roots 0..1938 inclusive (173771 leaves); 109 roots remained after a fail-closed numerical exception in root 1946. The partial minimum lower bound 0.22508000365354119 is not a full-domain bound.
* F8a R2.1: [candidate correction and composite-verifier tests](archive/reviews/paper1/final_review_20261222/F8a_R2_1). The previously problematic subtree was completed in a short test. Subject to independent audit, retain the frozen 1939 R2 roots and compute the remaining 109 in a separate R2.1 state with identical inputs and domain; verify the complete combined topology and rigorous bounds before claiming full separation. At present neither the remaining real roots nor the combined real-domain verification have been reported complete. A synthetic composite test is not a certificate. No long replay was initiated during preparation of this consultation revision.
* The historic R0 value and 801960 accepted leaves (399349 screening + 351418 projected Fock + 51193 second-order) are retained for numerical comparison only, not as the proof of the slab. The conditional implication in the article follows if the corrected full covering has lower bound strictly greater than decimal 0.22508. The separate already certified rational witness is below 0.225071591802387. Proposition 4 depends on F8g/F8f and is separate from the incomplete local slab comparison.
* The funding, acknowledgments, conflict-of-interest and final APS-specific AI disclosures still require author confirmation before submission. The current consultation text omits placeholders. Full model/tool roles are recorded in the frozen v0.15 and review archive; the concise disclosure in the PDF is intended for consultation. The DOI-bearing final archive remains pending.

The consultation draft deliberately retains the theorem statements, proof assumptions, numerical tables, both witness bounds, and the outer-domain restriction, without extending to a global three-dimensional optimization.


## Final scientific consultation revision 0.17 (23 December 2026)

This revision preserves all mathematical statements, equations, numerical tables and figures in [v0.16](PROVENANCE.txt). The original [Lean compilation log](PROVENANCE.txt) is included in lean/verification_20261223. The five scalar/algebraic lemmas were checked with Lean; this is not a formalization of the full Fourier analysis or interval certificates. The author reported a subsequent cleanup run with EXIT=0 and no warnings; the exact log of that second run has not been supplied.

The F8a replay status is unchanged: 1939/2048 roots completed with the corrected R2 implementation; 109 real roots remain. The R2.1 correction and composite-verifier test results are included as reproducibility records; combination of completed real roots, the remaining real roots and independent verification of the full topology and margins is outstanding. The old R0 numerical lower bound is preliminary. The exact conditional implication and the separate certified witness are retained; global Helstrom optimization belongs to another paper.

Updated bibliography: Turner et al., accepted Physical Review Letters (2026), DOI 10.1103/bw5v-kqkl (University of Nottingham institutional repository, https://nottingham-repository.worktribe.com/output/72811146); Mele et al., IEEE Transactions on Information Theory Early Access (2026), DOI 10.1109/TIT.2026.3744994 (author publication page https://sites.google.com/sns.it/francescoannamele/papers). Final volume/pages were not inferred. APS AI disclosures were clarified in the manuscript and applicable captions (https://journals.aps.org/authors/appropriate-use-ai-tools); precise model versions and author declarations are pending for final submission, not presented as placeholders in the consultation PDF.

No new long calculations were launched for this revision.
