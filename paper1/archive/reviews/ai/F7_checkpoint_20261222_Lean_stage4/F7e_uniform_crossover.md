# F7e: uniform crossover and two-sided estimate (candidate), 22 December 2026

This note extends the separately archived phase correction and exactly-four
simple roots certificate. It is not a novelty or publication claim. No
additional interval run is needed for the analytic derivation below, but
it awaits independent critical review.

## Correction to the latest Meta audit

Meta's leading and next-order formulas, its positivity argument at phase
cancellation, and the conclusion mu <= tanh(2|s|) agree with the corrected
F7e. There is nevertheless a missing cross term in the intermediate
Cauchy-Schwarz bound asserted in paragraph 4. In the notation p=|F(-t)|^2,
r=|F(t)|^2, w_A = integral (1+b)(1+2b)p, the correct estimate is

    (I_A+|C|)^2
    <= w_A integral [sqrt((1+b)p)+sqrt(br)]^2/(1+2b)
    <= w_A integral (p+r)
    <= w_A.

All integrals in this display run over [q,infinity). The first inequality
is integral Cauchy-Schwarz applied with the factor sqrt((1+b)(1+2b)p).
The second is pointwise Cauchy-Schwarz on the vectors
(sqrt(1+b),sqrt(b)) and (sqrt(p),sqrt(r)). Meta omitted the positive cross
term 2 sqrt(b(1+b)pr) in the squared numerator. Its stronger proposed
w_A(P_A+P_B/2) bound is not justified and in fact fails for equal narrow
low-frequency spectral bumps (in the symmetric narrow-bump, t0->0 limit,
(I_A+|C|)^2/w_A -> 1 while P_A+P_B/2=3/4).
F7d section 2 already uses the valid inequality. Thus the original final
bound survives, also for F(0)=0 with finite integrals and both ray masses
positive. F7c's infrared exclusion and existence proof require only the
upper bound mu=O(q ell^2) and the uniform nonvanishing of |F(0)|, not a
uniform positive lower bound on |Re(F(0)^2)|. No F7c/F7d correction is
forced by this particular defect.

Meta's revised phase-zero expansion is valid with the stated covariance
conventions. The term sigma in its finite residuals equals minus our
epsilon=Im(overline(F(0)^2))/|F(0)|^2; the basis conventions produce the
same operator norm. Its claimed coefficients match the prior independently
executed interval certificate. This is an analytical cross-check; Meta
has not supplied a new executable implementation.

## Uniform second term

For the normalized sharp Gaussian family with u in [0,1], fixed
finite nonzero s, set ell=log(1/q), h=|sinh(2s)|, c(u)=|F_u(0)|^2,
d(u)=overline(F_u(0)^2), G(u)=Re d(u),
P(u)=(Id+J(d(u))/c(u))/2, where J maps a complex z to
[[Re z, Im z],[Im z,-Re z]]. As established in F7c, c has a positive
uniform lower bound. Let the finite residuals be

    a_j(u)=lim [I_j(q,u)-c(u) ell/(2 pi)],
    c_1(u)=lim [C(q,u)-d(u) ell/(2 pi)],
    M_j0(u)=a_j(u) Id+J(c_1(u)),
    N(u)=P(u) Z M_B0(u)+M_A0(u) Z P(u).

The residuals converge uniformly: near zero the subtracted integrands
are uniformly bounded by the amplitude Lipschitz and kernel estimates
(F7e/F7c); the omitted [0,q] terms are O(q). Away from zero, continuity
in u follows by dominated convergence, using the uniform Fourier
1/|t| bound from the AG analytic audit (integration by parts, H with a
finite jump and an integrable piecewise derivative, with u in [0,1]).
Equivalently, on the away-from-zero portion Parseval and L2 continuity
also suffice. Thus a_j, c_1, M_j0, N and P are continuous in u.

The matrix factorization from F7e, with its uniformly positive c,
gives uniformly

    A_j = sqrt(2q) [sqrt(c) ell P + pi M_j0/sqrt(c) + o(1)].
    A_A Z A_B^T = 2 q ell [G(u) ell P(u) + pi N(u) + o(1)].

Indeed the inverse-square-root factor differs from Id by O(q ell^2);
the rescaled leading ell term therefore receives O(q ell^3)=o(1).
The noise denominator correction contributes O(q ell^2)=o(1), and
the product of the two O(1) remainders divided by ell is o(1).
The relation PZP=G/c P gives the first term. Hence

    mu(q,u)/(2 h q ell) = ||G(u) ell P(u) + pi N(u) + o(1)||_2,   (1)

with uniform o(1).

## Crossover theorem near each of the four simple roots

Let u_i be one of the four simple roots established under the F7c
quadrature budgets in certify_phase_zeros.py. For u(q)=u_i+xi/ell,
with xi in any fixed compact real set, smoothness of G and continuity
of P,N yield, uniformly for xi in that set:

    lim_{q->0} mu(q,u_i+xi/ell)/(2 h q ell)
       = || G'(u_i) xi P(u_i) + pi N(u_i) ||_2.                  (2)

The phase-cancellation positivity proof shows that at u_i there
is a nonzero off-diagonal entry of N in the basis adapted to P.
Consequently the right-hand side is positive for every real xi:
the rank-one first term affects only the first diagonal entry.
The boundary layer in u has width O(1/ell), within which
mu has order q ell. For fixed u outside the zeros, order q ell^2
is recovered. The homodyne gap follows uniformly by multiplying
the mu asymptotic by phi_normal(1)/2, since mu tends uniformly to 0
and the quadratic error remainder is negligible on the q ell scale.

## Uniform two-sided estimate on the entire preparation range

In fact (1) implies positive constants K_-,K_+,q_0, depending on fixed s
and the family, such that for every 0<q<q_0 and all u in [0,1],

    K_- q ell (1 + ell |G(u)|)
    <= mu(q,u)
    <= K_+ q ell (1 + ell |G(u)|).                              (3)

Proof: the upper bound follows from (1), ||P||=1 and uniform boundedness
of N and the remainder. For the lower bound define the continuous function

    B(u)=max(||P N (Id-P)||_2, ||(Id-P) N P||_2).

At each zero u_i, B(u_i)>0 by the positivity argument in the phase
correction (at least one of the finite residuals B_A,B_B is nonzero).
Choose neighborhoods of the four zeros on which B>=b>0. For sufficiently
small q, projection of (1)'s matrix to these off-diagonal blocks gives
a uniform lower bound pi*b/2, because the leading P term projects to zero.
Also its norm is bounded below by ell|G|-M for some finite M from
the reverse triangle inequality. Combining these two bounds yields a
positive constant times (1+ell|G|) in these neighborhoods.
On the compact complement, |G| is bounded below by a positive constant
because there are no other zeros; the reverse triangle bound alone
then gives the same conclusion for q sufficiently small.
Multiplication by 2h q ell proves (3). No estimate of the numerical
constants K_-, K_+ is needed for this existence statement.

This sharpens both the old false uniform equivalence and the weaker
uniform upper bound. In particular there IS a uniform positive lower
bound of order q log(1/q) for the *specified* sharp Gaussian family.
The result is not asserted for arbitrary spectra, zero squeezing, or
other measurement models. Independent proof audit is the next task.
