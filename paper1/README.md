# Paper 1: manuscript, data, proofs and code

K. Piech, *Optimal homodyne discrimination of Gaussian field states in a Rindler wedge: unique thresholds and infrared crossover*, version 1.0.8 (23 December 2026). Preprint version, not yet peer reviewed. The archived data and code are release 1.0.1; later manuscript versions change only the AI Use Disclosure and Ref. [15].

## What is here

| Folder or file | Content |
|---|---|
| [`Horizon-Paper1-v108.pdf`](Horizon-Paper1-v108.pdf), [`.tex`](Horizon-Paper1-v108.tex) | The paper and its LaTeX source (REVTeX 4.2; uses `figures/`) |
| [`EVIDENCE_MAP.md`](EVIDENCE_MAP.md) | For each theorem, equation and table: the files that support it and the scope of each check |
| `data/`, `plot_results.py`, `figures/` | Numerical data behind the figures, the plotting program, and the figures (PDF, PNG, EPS) |
| `evidence/` | Short proof records, corrections ([`evidence/ERRATA.md`](evidence/ERRATA.md)) and the independent audit programs with their logs (`evidence/astra_v017/`) |
| `lean/` | Lean 4 sources and build logs for the algebraic lemmas |
| `frozen/` | The fixed program behind the sensitivity tables |
| `archive/` | Full certificates and replay records cited by the evidence map, under their original paths |
| `SHA256SUMS`, `PROVENANCE.txt` | Checksums of every file, and how this folder was assembled |

## Status of the results

* Theorems 1–3 and Proposition 4 rest on the analytic proofs in the paper together with the interval certificates listed in the evidence map.
* The comparison with unrestricted (Helstrom) measurements over the narrow interval Q_h is **conditional**. The corrected cover has accepted 1,939 of 2,048 initial rectangles; it is not a completed certificate.
* Lean checks the stated algebraic lemmas and conditional implications. It does not formalize the Fourier analysis or the interval computations.

## Quick checks

```
sha256sum -c SHA256SUMS
python3 plot_results.py                                    # numpy, scipy, pandas, matplotlib
python3 evidence/witness_correction/certify_witness.py     # numpy, scipy, python-flint 0.9.0
```

The archived release (Zenodo and GitHub source downloads) contains the data and code without the two manuscript files; there, add `--ignore-missing` to the first command. The second command redraws all figures and compares them with the recorded optima. The third proves the upper bound P_H < 0.225071591802387 at one rational receiver setting, in a few seconds. Do not use `python -O`, which disables the assertions.

## Reading the historical records

Files under `archive/` and most of `evidence/` are unchanged working records, some of them in Polish. They may name local folders, earlier version numbers, or a private working repository that is not needed to use this material. Reports of independent replays, some of them prepared with AI tools, are included where the evidence map relies on them. Earlier manuscript drafts, review correspondence and internal notes are not included. Where a record was later corrected, `evidence/ERRATA.md` and the evidence map take precedence.

Licence: code MIT; data, certificates, figures and accompanying text CC BY 4.0 (see the repository root). The manuscript (`Horizon-Paper1-v108.pdf` and `.tex`) is © 2026 Krzysztof Piech and is not covered by these licences; its licence will be set with the arXiv preprint.
