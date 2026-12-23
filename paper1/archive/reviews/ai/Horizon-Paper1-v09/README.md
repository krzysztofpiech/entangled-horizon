# Weighted projections at fixed preparation in a Rindler wedge — review draft 0.9

Use a fresh extracted copy. Verify with sha256sum -c SHA256SUMS before regenerating files. Run in this directory with Python 3, NumPy 2.3.5, SciPy 1.17.0 and Matplotlib 3.10.8. The dense five-mode calculation requires substantial memory. No remote repository is needed for numerical evaluation.

    export OPENBLAS_NUM_THREADS=1
    python sensitivity.py
    python ablation.py
    python stress.py
    python stress.py --both
    python stress_bounds.py
    python scan_prep.py
    python figures.py
    python order_check.py
    python order_check.py --both
    python bounds.py
    python verify_fock.py
    python check.py
    pdflatex Horizon-Paper1-v09.tex
    pdflatex Horizon-Paper1-v09.tex

The scripts overwrite derived outputs. check.py compares the principal table entries with the TeX source at displayed precision and checks the D basis comparison. Small differences in optimizer endpoints or eigensolver roundoff may trigger its strict assertions across platforms.

* AG04/ag04_results.csv is the archived input. The workflow begins at saved candidate parameters, not the historical global search. Ignore old direct-error rows with duplicate keys. recheck.csv documents the earlier 30-setting comparison. benchmarks.csv and fidelity_minima.csv are historical references.
* sensitivity.csv stores the starting settings and local refinements. Both objectives use refined settings. candidates.csv gives both errors on every mode, including 16 table1 records (Tables 1 and 4), 24 substitutions and 16 restricted records (Table 1a). Angles in radians. Upper-triangle covariances. Figure 1 uses the objective-specific rows.
* bounds.csv evaluates Table 2 from regenerated covariances. Use renormalized errors. fock_check.csv checks D in a common transformed basis. Projection bounds apply only in the original basis.
* stress.csv and stressM.csv give sharp and tapered Rindler responses with sharp and tapered Minkowski envelopes respectively. Table 3 uses s=3. Table 3a uses stress.csv and stress_bounds.csv. threshold.csv corresponds to Figure 2 and prep.csv to Figure 3. Run figures.py after sensitivity.py to replace its preliminary figure with the final one. order_check.py checks fixed settings at order 280 against the saved order-200 run. This does not certify the search or all numerical errors.
* LEAN01.md records the author's original check. Spectral.lean is a separate proposed extension not compiled here and excluded from the manuscript's formal verification claim. With Mathlib in the appropriate Lean environment run lake env lean Spectral.lean. The two statements use scalar quadratic forms and the action on a vector respectively.
