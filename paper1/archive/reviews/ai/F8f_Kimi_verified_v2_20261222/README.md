# F8f v2 — independent audit accepted; implementation hardening
22 December 2026. Preserve all prior F8f and manuscript v0.9 sources.

## Kimi audit verification
The user supplied independent audit F8f_Kimi_audit.zip, SHA-256
a3ca0544486b2187cf4a541632e3ddd166242453ba8a0d647e70d53db71d879b.
Original ZIP and report are copied unchanged in Kimi/.
Tested ZIP CRC, all 35 manifest entries and exact agreement of the
standalone report with its ZIP member. Input archive hash agrees with
the handed-off package 168c38725fe78a47915ace26cbd47f04330660b45536a7911ba536c59776cd9f.
Compared six parsed JSON outputs against our archived originals:
remainder, corners, witness, cell 82400, final state and forced-resume
state: all exactly equal. Kimi executed its new tests and reported
46.737 seconds total, including a real SIGKILL/restart. We verified
the supplied artifacts and matching JSON, not its execution environment.
Verdicts: mathematical PASS conditional on F7c; prototype PASS with
limitations; reproduction PASS. No globality or uniqueness claim.

Minor correction to the wording of Kimi section 3.1: the Gaussian
Wigner density has covariance proportional to V in the chosen
quadrature convention; V^-1 is the precision in its exponent, not the
covariance. The convolution proof and its conclusion are unchanged:
use the matching displacement normalization and the additive covariance
law V=Gamma+B. Our original derivation uses Gaussian characteristic
functions and does not rely on the misworded statement.

## v2 implemented improvements
- Preserve the audited check_remainder.py/check_corners.py and F7c
  mathematical kernels exactly. Only the surrounding fixed-q_h
  prototype is changed.
- Known numerical failures, including failed corner computations,
  cause subdivision or explicit unresolved leaf at the maximum depth,
  never acceptance. Unexpected exceptions abort safely. Do not silently
  process an incomplete certificate.
- Source fingerprints and Python/NumPy/SciPy/python-flint versions,
  precision and cutoff are checked on both resume and verification.
  Also check a canonical JSON state digest; this detects accidental
  modification, not a cryptographic signature against a malicious writer.
- Linux/WSL advisory flock denies concurrent writers to the same state.
  Atomic rename and file/directory fsync remain. The portability and
  failure semantics of nonlocal or non-POSIX filesystems are not tested.
- Explicit refusal of Python -O, even though assertions in the reused
  mathematical kernel would otherwise be disabled.
- Full independent r(e)play option is now the DEFAULT verifier:
  rebuild F7c panels, recompute every required derivative remainder and
  every unique corner, check metadata, complete partition, and all lower
  bounds. A structure-only check is explicitly labeled non-numerical.
  It is a replay of the same kernel, not an independently derived kernel.

## Executed v2 tests
- Stop after 3 iterations, resume remaining 12. Mathematical node and
  corner data are identical to the Kimi-audited v1 state.
- Full replay of 8 certified terminal cells, 15 fresh corners,
  P_H > 0.22508421259436 everywhere in the original ROOT rectangle;
  replay 8.36 seconds. No unresolved leaves.
- Deliberately changed source fingerprint and environment with valid
  resealed state digest: rejected.
- Modified state without recalculating digest: rejected.
- Deliberately inflated all stored corner bounds and recomputed leaf
  bounds and digest: structure-only correctly cannot detect numerical
  fraud, but full fresh replay rejects it.
- Injected corner failure: subdivided, nothing certified.
- Concurrent writer and -O mode rejected.
- All targeted tests PASS; no full-domain scan.
We did not repeat Kimi's SIGKILL test on v2; its original test concerned
v1. The atomic-save design is retained. The failure-injection test and
full replay are new checks for v2. These changes have NOT yet received
an external independent review. Globality remains open.

## Reproduction
Use original audited F8f and F7c folders on PYTHONPATH with Python
3.12.16, NumPy 2.3.5, SciPy 1.17.0, python-flint 0.9.0. Use a fresh
state path, rather than overwriting archive evidence.
  python adaptive_f8f_v2.py --steps 3 --state fresh/state.json
  python adaptive_f8f_v2.py --steps 80 --state fresh/state.json
  python verify_checkpoint_v2.py fresh/state.json
For negative tests, set F8F_V1_STATE to original adaptive_state.json
from F8f_S3_82400_20261222; stage the archived v2 state in working dir.
  python test_hardening.py

The v2 prototype remains hard-coded to the audited small rectangle and
q_h slab. Production generalized 3D certification will need an explicit
configurable domain, exact subdivision across spectral panel boundaries,
appropriate q-corner handling and fallback for cells lacking positive
mixture covariance. Do not deploy it into the currently running
Antigravity process or confuse its partial coverage with full Q_h.
