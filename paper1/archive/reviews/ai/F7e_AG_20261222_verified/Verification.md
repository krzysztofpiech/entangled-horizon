# F7e independent Antigravity audit, verified archive 22 December 2026

All 15 files in the internal SHA256SUMS match; ZIP SHA-256 matches
the sender's hash. The archive contains the full review, code, logs, CSV
and input snapshots. We read the report and inspected code; did not rerun
its 215-second independent calculation here. Main verdict: the corrected
F7e and two-sided uniform estimate are analytically supported and numerically
reproduced independently of grid.bin. All four finite remainder coefficients
are within our earlier Arb enclosures. The independent root count is an
important cross-check; the mpmath interval routine starts from rounded
mpmath quadrature nodes and weights with a padding budget, so a fully
separate verified certificate would also need explicit enclosures of those
nodes/weights. The previously reported Arb certificate remains the rigorous
numerical root certificate conditional on F7c bounds.

Accept E1: compactness and positivity on the entire zero set of G
eliminate the need for its finite cardinality in the uniform two-sided
bound (3); choose a neighborhood by continuity, then use a positive
minimum of |G| on the compact complement. Even the local crossover
formula requires only a given simple interior root, not the exact count.
Accept finite-residual proof refinement and O(1/ell) rescaled remainder.

One minor correction to AG's own large-|xi| profile statement:
if X_i is nonzero, ||T_i(xi)||_2 =
|G'(u_i)xi+2pi X_i|+O(1/|xi|), not
|G'(u_i)||xi|+O(1/|xi|). Omitting the shift loses the O(1) term; it
does not affect the leading rate or the exact minimum at shifted xi.
The finite sampled range of K_eff is exploratory and not a uniform
numerical certificate of sharp constants. Our analytic theorem only
needs existence of positive constants, not those numerical estimates.
All earlier sources and frozen manuscript remain unchanged.
