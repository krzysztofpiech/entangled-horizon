# Paper 1 v0.12 • 22 December 2026

Working manuscript for final critical review. Built from v0.11 (97518f1) with the F10 math corrections (f530338) and the F8a comparison in section 6 and the appendix. Run pdflatex on Horizon-Paper1-v012.tex three times. Figures are supplied. The plot script uses the accompanying data.

## Evidence and limits

The received abridged F8a archive passed CRC. All 24 supplied files listed in its internal manifest matched SHA-256. The absent 25th entry global_3d_unresolved.csv.gz belongs to the wider 3D screen. The separately supplied SHA256SUMS(1) describes F8g Kimi. The standalone F8a report matched the archive. The evidence folder is a selection. Its SHA256SUMS is the original AG manifest for provenance, not a manifest of this selection.

Run tests in a copy of evidence with python-flint 0.9.0, NumPy and SciPy. Set OPENBLAS_NUM_THREADS=1. Running python prep_qh_slab.py reproduced the interval input byte for byte. Running python verify_step3_arb.py reproduced four point tests and the combined slab CSV byte for byte. It aggregates existing results for the 3D screen. Running python fixed.py uses the three archived decimals directly and reproduced the upper bound below 0.225071591802387 at N=320. Running certify_witness.py instead searches first and changed the final phase from 2.22318687 to 2.22318678 in our environment. Both witnesses meet the comparison target. The sharper F8f witness uses different decimals.

The C++ run (23317.53608 seconds, 8 threads) was inspected, not repeated. Build flags are in the source header. Arguments are qh_slab_inputs.json 0.22508 8. The 32 by 64 initial grid has shared boundaries and an upper endpoint beyond 2 pi. The heuristic selects subdivision only. Reported counts add to 801960. A sampled log cannot independently reconstruct every branch. Check library cosine padding, floating-point residuals, truncation and the Taylor bound before removing the qualification in section 6. No new Lean verification is claimed.

The separate CSV aggregates give 391 contiguous rational intervals from 2^-34 to 16, 54 fully excluded and 337 partially open with 1304815 unresolved boxes. Weighting residual area by interval width yields 99.060443% excluded, or 95.502109% with logarithmic width. These are aggregate volume statistics, not confidence levels. The original box list was unavailable. No claim in this revision requires the 3D percentages.
