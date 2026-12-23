# Horizon 0.17 | Independent referee checks

The accompanying PDF is the report. Its LaTeX source is report/main.tex. Build it twice with pdfLaTeX from the report directory. The referee's calculations and replay logs are grouped by topic below. Some filenames from the author's evidence map are retained as input identifiers. Manuscript files and private repository sources are excluded.

## What was verified

| Report pages | Evidence | Scope |
|---|---|---|
| 2–3 | review/attainment | Direct covariance versus singular vectors and generalized spectrum, 20 floating-point tests |
| 4–5 | threshold/bracket, threshold/BOUNDS.md | Independent 240-bit spectral integration and slopes at two exact dyadics |
| 5 | review/replay_threshold, threshold/grid_edges | Regenerated the grid and C++ cover. A separate 220-bit evaluator checks the same grid at the anchor, ultraviolet boundary and both band edges |
| 6 | infrared/root_interval, residue_interval, residue_bounds.md | Independent integer sign brackets, analytic count in the report, Arb evaluation of regularized coefficients |
| 6 | review/replay_roots.log | Replay of the author's phase checker, including the 56 sign-definite complements |
| 7–8 | helstrom/check, derivation.md | Independent interval checks of the exterior and both feasible points. Two-sided enclosures at rounded Table I settings |
| 7–8 | review/replay_outer | Replay of screening, required initial cells, and the author's two witness calculations |
| 8 | review/envelope, recheck_aux | Independent check of the auxiliary envelope integral and corrected rerun on a temporary in-memory copy |
| 9 | helstrom/records, review/check_slab_inputs | Rational arithmetic on the recorded data and independent interval verification of the 12 input entries for the slab |
| 10 | threshold/controls, infrared/check_ir, infrared/check_curve | Independent floating-point control tables, phase and crossover curves, and interpolation diagnostic |
| 11–12 | review/package_check, figure_labels, metadata | Manifest, TeX, plotting pipeline, physical numeral heights and journal DOI metadata |

Each listed program has a sibling .log where applicable. Analytic budgets are in the topic notes, code docstrings and report. Standard Arb/Acb enclosure arithmetic and the stated hand estimates are assumed. No formalization of these computations is claimed. Numerical sensitivity is separate from enclosure. Inspect the logs for radii rather than inferring them from the rounded report text.

The 168-bit second continuum cover and Lean builds were inspected from existing records. No repeated run of that cover or Lean build, global Helstrom search, or completion of the local slab was attempted. Neither the session summary nor the input check validates the incomplete covering.

## Running the new checks

Run commands from this directory in a fresh writable copy. Tested with Python 3.12.14, python-flint 0.9.0, NumPy 2.3.5 and SciPy 1.17.0 on Linux x86-64. The figure pipeline also uses matplotlib 3.10.8 and pandas 2.2.3. Physical numeral measurements use PyMuPDF 1.26.6 and fontTools 4.61.1. Use normal Python with assertions enabled. Keep the two topic directories and review/ together.

    unset PYTHONOPTIMIZE HIGH
    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
    python3 review/attainment.py
    python3 threshold/bracket.py
    python3 threshold/controls.py
    python3 infrared/root_interval.py
    python3 infrared/residue_interval.py
    python3 infrared/check_curve.py
    python3 helstrom/check.py
    python3 review/envelope.py

These commands need no repository files. The control settings are numerical inputs from the two rows of prep.csv identified in threshold/controls.py. The regularized integral check uses the sign brackets in root_interval.log. The first six decimal places of some results should be compared only after rounding. Floating-point eigensolver proposals, timing and ball formatting can vary across machines.

Extract the supplied review ZIP into pkg/ so that pkg/EVIDENCE_MAP.md exists. For the package comparison, place the separately provided paper in ../attachments/any-folder/Horizon-Paper1-v017.pdf. The manuscript build uses TeX Live, REVTeX 4.2f and its required packages on the TeX path. The script creates build/ and runs the plotting code only on copies. The initial local TeX installation lacked REVTeX. The final package_check.log records the successful run after supplying the class and its files. The font-cache warnings had no effect on the tabulated plot data. The command for metadata queries Crossref using the published DOI strings and requires network access.

    python3 infrared/check_ir.py pkg
    python3 helstrom/records.py pkg
    python3 review/figure_labels.py
    bash review/package_check.sh
    python3 review/metadata.py

## Replays requiring the author's additional files

The reference files are identified by their hashes in review/inputs.sha256. The two entries under attachments/ are logical input names. The grid entry is a generated intermediate. Use trusted copies of the input programs in an isolated environment. The commands below run the author's code. Obtain the specific versions through the evidence map or the public archive when available. Put working copies in ext/ and retain the indicated paths. Some replay programs write output next to their sources. Start with no verify_f7d or rerun_aux directory.

* Base revision a09f59cbf1a663c1694aca8a0fd06603a710fbcd supplies reviews/ai/F7_checkpoint_20261222/Horizon_F7c.zip and Horizon_F7d.zip. Place both in ext/ and unpack the first to ext/Horizon_F7c/.
* From the same base, place reviews/ai/F7_checkpoint_20261222_AG_Meta_Qwen/certify_phase_zeros.py in ext/roots/. Save reviews/ai/Paper1_v012_working_20261222/Horizon-v012-review.zip as ext/v012.zip.
* From 12b530e32da26384d07f2ceb06f8a9ed205c4847, reviews/ai/F8f_interpolation_20261222, use the three check scripts and F8f_interpolation.md in ext/F8f/.
* From df0b6e79dcb25a6fe932577c8425796bf7364010, reviews/ai/F8g_qdomain_20261222, use q_screen.py, replay_strip.py, scalar_fidelity.py, strip_screen.py, IR_topology.gz and IR_summary.json in ext/F8g/.
* From f3500b2d66f63289c72f2230e5a549a7191b5029, place reviews/paper1/final_review_20261222/F8a_R2_1/qh_slab_inputs_r2.bits directly in ext/.

GNU g++ 14.2.0 with C++20, Bash, unzip, sha256sum and the Python stack above were used. The C++ replay disables fast math and floating-point contraction. Run the longer threshold regeneration separately from the point checks.

    (cd ext && bash ../review/replay_threshold.sh)
    python3 threshold/grid_edges.py ext/verify_f7d/Horizon_F7d/grid.bin
    python3 ext/roots/certify_phase_zeros.py ext/verify_f7d/Horizon_F7d
    (cd ext && bash ../review/replay_outer.sh)
    (cd ext && python3 ../review/recheck_aux.py)
    (cd ext && python3 ../review/check_slab_inputs.py)

The outer replay verifies the available subset of the two supplied manifests. The threshold replay checks its archive, regenerated grid hash and all 16 output rows. The auxiliary recheck verifies the exact old source hash, substitutes the single analytic envelope value 2 in memory, and checks the full decimal upper bound. Its proof is in the script and report. Neither witness needs the incomplete slab.

Use sha256sum -c SHA256SUMS at the top level to check this review bundle before running anything. The separate input list records provenance and is not the bundle manifest.
