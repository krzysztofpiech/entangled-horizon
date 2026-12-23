# Auxiliary witness correction (23 December 2026)

Historical source: v0.12 review package, evidence/certify_witness.py,
SHA-256 27248b0ceb791e8281eacd8e5fdfb47d34506476ead897cee62ce73b16284cf0.
Astra's independent review found that the unsplit Gauss rule for
the complex-transform envelope crossed a kink at v=0. The historical
source remains unchanged in its frozen archive.

The corrected script replaces this envelope with the analytic bound 2
for |Im t|<0.4, removes the unused faulty helper, fixes the exact rational
coordinates and asserts the exact comparison cutoff. Astra tested the
same envelope substitution, coordinates, and cutoff (review/recheck_aux.py
and .log); its independent helstrom/check.py also verifies both witnesses.
Reviewer C ran the full corrected script with python-flint 0.9.0. PASS.
The reported upper-bound ball is [0.225071591802386 +/- 4.23e-16].
Thus P_H <= 0.225071591802386423 < 0.225071591802387.
See evidence/witness_correction/witness_replay.log.

Run with Python, numpy, scipy, and python-flint (Astra used 0.9.0):
python certify_witness.py
Do not use python -O. The output is witness_certificate.json.
This witness is independent of the incomplete Q_h slab cover.
