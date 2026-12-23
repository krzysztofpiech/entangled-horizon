# F8f — dimension-independent interpolation certificates for Helstrom optimization
22 December 2026. Fixed sharp preparation a=1, s=3, equal priors, vacuum covariance Id.
New candidate analytical lemma and executed interval checks. No edits to v0.9.

## 1. Motivation and scope

Antigravity reported a second-order interpolation remainder of 113.5762606
for a cell with p in [0.9649658203,0.9650878906] and theta in
[2.261087681,2.264155643]. This is many orders larger than the error itself.
The log does not establish a failure of its underlying method; it suggests a
very pessimistic interval enclosure in Fock space. We can instead bound the
second derivatives in trace norm using classical Gaussian densities. This
does NOT replace the exact quantum objective by a classical decision rule.

The existing F7c audited spectral enclosures are used. The q_h certificate
for a=1 places q_h inside Q=[0.0862264249019950,0.0862264249019954].
The pilot difference P_H(q_h)-P_H(q_free) is about 2.74e-5, so cell remainders
should be much smaller than that near competing minima.

## 2. General lemma (local positive Gaussian mixture representation)

Let V(z) be a C² centered one-mode physical covariance on a closed box.
Choose a FIXED pure Gaussian seed covariance Γ (positive definite, det Γ=1)
so that B(z)=V(z)-Γ is strictly positive definite throughout the box.
Then the state has the Gaussian displacement-mixture representation

    ρ(V(z)) = ∫ g_{B(z)}(x) D(x) ρ(Γ) D(x)† dx.

Here x is the displacement in the real covariance convention, with
g_B a normalized centered Gaussian. This follows by multiplication of
Gaussian characteristic functions. A global Glauber P function is
unnecessary: one can choose Γ=V(z0)/sqrt(det V(z0)) at a mixed center,
or its nearby exact rational/dyadic pure covariance. The seed must
remain fixed during differentiation and throughout the box. Separate
seeds for the two hypotheses are allowed. Each displaced seed has
trace norm 1, so for any single coordinate t (holding the others fixed),

    ||∂²_t ρ||_1 ≤ ∫ |∂²_t g_B(x)| dx.

This is the same coherent-mixture contraction principle as Richter,
Wiedenmann and Breuer (2022), Eq. (35), Appendix B
(DOI 10.1088/1367-2630/aca92b); with a squeezed pure seed it also follows
by Gaussian unitary conjugation. Positivity on the box is a required
test, not a generic assumption about all Rindler covariances.

Put A=B^(-1/2) B' B^(-1/2), H=B^(-1/2) B'' B^(-1/2).
Let Z=B^(-1/2)x be standard normal at the evaluation point. Differentiate
at fixed x. The log-density derivative is
  l' = (Z^T A Z - tr A)/2.
The second derivative, after adding (l')², gives

    g''/g = 1/2 (Z^T H Z - tr H)
          + 1/4 [(Z^T A Z - tr A)^2 - 4 Z^T A² Z + 2 tr A²].

The first term belongs to the second homogeneous Gaussian chaos, the
second term to the fourth (Wick polynomial), so they are orthogonal
in L²(g dx). In a basis diagonalizing A, with eigenvalues a_i, the
fourth-order term is

    Σ_i (a_i²/4) H_4(Z_i)
    + Σ_{i<j} (a_i a_j/2) H_2(Z_i) H_2(Z_j),

where H_2(x)=x²−1, H_4(x)=x⁴−6x²+3 and E H_j²=j!.
Independence and orthogonality yield

    E[(g''/g)^2] = tr(H²)/2 + (tr A²)^2/2 + tr A⁴
                ≤ tr(H²)/2 + 3(tr A²)^2/2.

By Cauchy–Schwarz,

    M_t(V) := sqrt( tr[(B^-1 B'')²]/2
                       + 3 (tr[(B^-1 B')²])²/2 )
    ||∂²_t ρ(V(z))||_1 ≤ M_t(V).                         (A)

Trace invariance under similarity removes the need to enclose matrix
square roots, and entrywise interval arithmetic on 2×2 matrices suffices.
B',B'' are simply V',V''. The equality is the exact Gaussian second
moment; (A) uses the elementary tr A⁴ ≤ (tr A²)². Domination for
differentiation under the trace-norm integral follows from uniform
strict positive definiteness on a compact box, bounded covariance
derivatives and Gaussian decay. All quantities refer to a fixed seed,
not a parameter-dependent squeezing transformation.

## 3. Multilinear corner interpolation

For any Banach-valued C² function D on a box with side widths Δ_i, let
L_i interpolate in coordinate i. In one variable the norm of the
linear-interpolation error is ≤ Δ_i² sup ||∂²_i D||/8 (integrate the
one-dimensional Green kernel or twice integrate the second derivative).
Each L_i is a contraction in supremum norm, and telescoping w.r.t.
coordinates yields

    ||D(z)-L_1...L_d D(z)|| ≤ Σ_i Δ_i² sup ||∂²_i D||/8.

No mixed partial derivatives are needed. Take D=ρ_E−ρ_S; the multilinear
interpolant is a convex combination of the corner D's, with a common
physical Hilbert space, and the trace norm is convex. Hence

    P_H(z) ≥ min_{corners} P_H(corner)
             − Σ_i Δ_i² [sup M_i(E)+sup M_i(S)]/32.      (B)

This is useful because the remainder is quadratic in side widths and
independent of the Fock cutoff dimension. The scalar P_H corner
bounds may be evaluated in a DIFFERENT common symplectic frame at
each corner; no matrix interpolation in those moving frames is used.
One can also enclose an entire very thin q slab at each p,theta corner
and interpolate in p,theta only. This avoids doubling the corner count.
Use exact inputs, interval derivatives, and validated corner lower
bounds. If positivity or any required interval test fails, subdivide or
fall back to another rigorous method. Do not silently accept the box.

## 4. Executed tests at the two reported Antigravity cells

Using python-flint 0.9.0, precision 220 bits, rebuilding F7c spectral
panels with the existing analytic error budgets, automatic derivative
series of order 2, checked B[0,0]>0 and det B>0 for both hypotheses.
Both cells include the entire conservative q_h slab. The resulting
guaranteed error corrections and lower bounds on P_H, rounded OUTWARDS:

| p endpoints | theta endpoints | Remainder upper | P_H lower over whole cell |
|---|---|---:|---:|
| 0.9641113281, 0.9641418457 | 1.793990531, 1.794757522 | 3.456e-7 | 0.228615159 |
| 0.9649658203, 0.9650878906 | 2.261087681, 2.264155643 | 8.504e-6 | 0.226777137 |

The second bound improves the reported 113.5762606 remainder by
roughly 1.34e7 if the logged remainder uses the same units; regardless
of that comparison both our cells meet the target P_H>0.22508.
The reported AG values are only used to select the boxes, not to
certify any corner or derivative. No other boxes were covered.

Corner method: simultaneous one-mode symplectic reduction of S,E
to diagonal covariances, via generalized eigenvalues of (E,S),
followed by a fixed positive balancing squeeze. Evaluate raw Fock
matrices at N=320 using the previously validated centered-Gaussian
recurrence. On each parity block D choose approximate real
eigenvectors Q and eigvalues Λ from ordinary floating arithmetic.
Treat those floats as exact dyadic trial values, NOT as spectral
certificates. For the upper trace norm,

    ||D||_1 ≤ Σ_j |Λ_j| ||Q_j||² + sqrt(n_block)||D-QΛQ^T||_F.

All products and residuals are enclosed in Arb. The raw compression
tail for each state is bounded by the familiar Gaussian photon-number
generating function, evaluated at an explicit positive t where each
factor is positive; see F8a/F8 pilot for derivation:

    τ_N ≤ exp(-Nt) / sqrt( Π_i [1-(v_i-1)(exp(t)-1)/2] ).

The unnormalized compression differs in trace norm by at most
2√τ_N, by the gentle measurement inequality (also follows on pure
states by an explicit rank-two calculation, then convexity and Jensen
on mixtures). Thus the quantum error lower bound is
1/2 − (Σ parity nuclear upper bounds)/4 − (√τ_S+√τ_E)/2.
No normalization assumption for the truncated matrix is made.

## 5. Certified free-q witness

For exact decimal rational parameters
    q=0.09076152376839089, p=0.9612036241628117,
    theta=2.2231869294090307,
at N=320 the upper bound is

    P_H < 0.225071591802364 < 0.225072.

For each raw difference parity block D, let W=Q sign(Λ) Q^T,
where Q,Λ are merely floating-point trial values stored as exact
dyadics. Define e≥||Q^T Q-Id||_F using Arb. Then
||W||_op≤||Q^TQ||_op≤1+e, so ||D||_1≥tr(WD)/(1+e).
The two trace-norm lower bounds are summed; raw compression
cannot increase the infinite-dimensional trace norm, so no
tail correction is needed for this witness upper bound on error.
The output certified by Arb is in witness_result.json.

Thus F8's free-q witness requirement is now met, independently
of Antigravity (conditional only on the already audited spectral
integral budgets and the standard Gaussian Fock representation).
If ALL p,theta of q_h's slab can be certified above 0.22508, this
witness proves that no global Helstrom optimum can have the
homodyne-optimal q_h. That universal premise is NOT yet established.
Global Helstrom value/location and uniqueness remain separate goals.

## 6. Reproduction and integration

Dependencies: Python, scipy, numpy and python-flint 0.9.0; immutable
F7c certify.py and prep.csv from Horizon_F7c.zip, with PROOF.md describing
spectral budgets. Add the directory with certify.py and prep.csv
to PYTHONPATH. Run without python -O:

    python check_remainder.py
    python check_corners.py
    python check_witness.py

Retain original AG certificate work. For unresolved S3 cells first
try (A) and (B), with per-hypothesis pure seeds fixed at box center.
Cache certified scalar corners, taking advantage of their validity
on the entire q_h interval. Work on the unresolved list first; only
then rebuild the full verified cover. One may use the better of
various lower bounds, never a float-only bound. Record coverage
identities, all unresolved cells, q slab, witness and checksums.
Do not infer global uniqueness from separating q_h.

## 7. Literature and limitations

Previous F9.3 identified the exact trace-distance P/Q bracketing
of Richter et al. (2022), and classical-limit convergence of Richter
and Breuer (2024). The present proof uses standard Gaussian
differentiation, Hermite orthogonality and multilinear interpolation;
we assert no publication priority for the lemma. Bittel et al.,
Quantum 9, 1769 (2025), Eq. (10)–(12), derives general first
trace-norm derivative bounds, complementary when a positive
Gaussian mixture cannot be verified. No prior exact second-order
cell bound was found in the additional focused search; further
checking is warranted. See F9_4_literature.md. F8f remains a
candidate proof and partial interval certificate needing an
independent audit of the analytical derivation and code.
