# F7e — correction to the infrared theorem (research candidate)

22 December 2026. Preserve the earlier F7e for provenance. These results concern
the F7b/F7c/F7d covariance convention, sharp Gaussian family, N=6,
Lambda_M L=1/2, u=1/(a_p L) in [0,1], fixed finite nonzero squeezing s,
unrestricted weight, relative phase and one homodyne quadrature. No claim
about general detectors, new physics, or publication priority.

## 1. Defect in the original proof and test

F(t) = integral H(v) exp(-i u exp(v)+i t v) dv.
Put m=F(-t), f=F(t), b=(exp(2 pi t)-1)^(-1).
The cross integral is C(q) = integral_q^infty exp(-pi t)(1+b) overline(m f) dt.
Let c=|F(0)|^2>0 and d=overline(F(0)^2); |d|=c. These depend on u.
The earlier derivation and the Meta AI review mistakenly asserted overline(m f)=c+O(t).
The actual value at t=0 is d, which in general is complex. The earlier check_ir.py
therefore also extended the real cross component by c log(q_m/q)/(2 pi) and
the imaginary component by zero, making the check circular for the phase.
The physical convention keeps Z=diag(1,-1) fixed; silently rephasing F without
tracking the corresponding squeeze/correlation axes is not a valid correction.
The relative phase of the receiver has already been optimized in F7b.

## 2. Corrected uniform expansion

Write ell=log(1/q), h=|sinh(2s)|, g=cosh(2s)-1.
With the definitions of F7c, uniformly in u:
```
I_j = c ell/(2 pi) + O(1)
U_j = c/(4 pi^2 q) + O(ell)
C   = d ell/(2 pi) + O(1)
w_j = I_j + 2 U_j = c/(2 pi^2 q) [1+O(q ell)]
```
The amplitude bounds and Parseval argument in the original proof still apply;
the strictly positive uniform lower bound on c is established analytically
in F7c section 3, not merely by scanning u. Let
J(d)=[[Re d, Im d],[Im d,-Re d]], and P=(Id+J(d)/c)/2.
Because J(d)^2=c^2 Id and it is symmetric and traceless, P is an orthogonal
rank-one projector. Let M_j=I_j Id+J(C) and A_j=S_j^(-1/2) T_j.
Then M_j=(c/pi) ell P+O(1). The unchanged factorization yields
```
A_j = (Id+g M_j^2/w_j)^(-1/2) M_j/sqrt(w_j)
    = sqrt(2 c q) ell [P+O(1/ell)]
A_A Z A_B^T = 2 c q ell^2 [P Z P + O(1/ell)].
```
Write P=e e^T for real unit e. P Z P=(e^T Z e)P,
and e^T Z e=tr(P Z)=Re(d)/c. Thus ||P Z P||_2=|Re(d)|/c.
The operator norm is Lipschitz, proving the **additive** uniform expansion
```
mu(q,u) = 2 h |Re(F_u(0)^2)| q ell^2 + O(q ell)
1/2 - P_hom^opt(q,u) = phi(1) h |Re(F_u(0)^2)| q ell^2 + O(q ell).
```
Here phi(1)=exp(-1/2)/sqrt(2 pi). Constants may depend on fixed s.
Use the contrast R=(1-mu)^(-1), now mu=O(q ell^2), and
1/2-P_hom^opt=phi(1) mu/2+O(mu^2). The latter remainder is O(q ell).
A relative asymptotic equivalence holds for each fixed u with Re(d) nonzero
and uniformly on closed subsets with |Re(d)| bounded away from zero.
It fails uniformly on all u in [0,1] because the coefficient can vanish.

## 3. Phase cancellation with F(0) nonzero

At a fixed u with Re(d)=0 and c>0 let eps=Im(d)/c in {-1,1}.
We give a more precise candidate statement for this case. Set
```
B_j = lim_{q->0} [I_j(q)-eps Im C(q)]
X   = lim_{q->0} Re C(q).
```
These limits exist finitely because their leading logarithms cancel; the
integrands at zero have O(1) remainders after cancellation, and tails
are absolutely integrable. In the orthonormal basis e=(1,eps)/sqrt(2),
k=(1,-eps)/sqrt(2), Z swaps e and k, and M_j has entries
[[I_j+eps Im C, Re C],[Re C,I_j-eps Im C]].
Consequently, as q->0 at this fixed u:
```
M_A Z M_B = (c/pi) ell [[2 X,B_B],[B_A,0]] + O(1) + o(ell).
```
The matrix factors (Id+g M_j^2/w_j)^(-1/2) differ from Id by
O(q ell^2); multiplying these on either side cannot alter the leading
coefficient. The denominators sqrt(w_A w_B) are c/(2 pi^2 q)*(1+o(1)).
Therefore
```
mu(q,u)/(q ell) -> 2 pi h ||[[2 X,B_B],[B_A,0]]||_2.
(1/2-P_hom^opt(q,u))/(q ell) -> pi phi(1) h ||[[2 X,B_B],[B_A,0]]||_2.
```
The coefficient is strictly positive: B_A+B_B is the integral
of (1+b)(|m|^2+|f|^2)-2 eps Im(exp(-pi t)(1+b) overline(m f)).
Its integrand is bounded below by
(1+b)(1-exp(-pi t)) (|m|^2+|f|^2), strictly positive on a set of
positive measure by normalization. Thus B_A+B_B>0 and the matrix
is nonzero. This is a different regime, of order q log(1/q),
rather than q log^2(1/q). It still tends to random guessing.
This second-order result is an analytic candidate awaiting independent audit.

## 4. Corrected numerical checks

check_ir_phase.py changes the extension of C to the real and imaginary
parts of d log(q_m/q)/(2 pi). Existing F7c/F7d amplitude bounds still
justify the same error radii against d. The shared F7d grid is unchanged.
At q=2^(-10000), the corrected mu/(2 h c q ell^2) and its predicted limit are
```
u       ratio                 limit |Re(d)|/c
0       1.00287584184         1
0.5     0.89254881296         0.887991509116
1       0.61929903050         0.603106408455
```
These are consistency checks, not independent validation of enclosure budgets.

The same script evaluates Re(d) with Arb and the existing 480-node F7c
quadrature and analytic error padding (220-bit precision).
It establishes opposite strict signs at each pair of exact decimal endpoints:
```
(0.135,0.136)  +,-
(0.405,0.406)  -,+
(0.675,0.676)  +,-
(0.944,0.945)  -,+
```
Under those error budgets, continuity implies at least four distinct roots
in these disjoint intervals. F7c guarantees c>0 throughout.
An exploratory SciPy quadrature and root search puts roots near
u=0.13540374146, 0.40599438238, 0.67591886923, 0.94475736007,
corresponding to a=7.3853203, 2.4630883, 1.4794675, 1.0584728.
These decimal root estimates are not certified; the sign brackets are.
We have not proved there are only four roots or that all roots are simple.

## 5. Spectral zero and earlier stages

If instead F(0)=0 with F analytic near zero, both ray masses positive and
the same integral structure and normalization, the separate argument in
F7e remains valid: the integrals converge, the matrices converge,
|C|<sqrt(I_A I_B), at least one T_j is invertible, and mu(0)>0.
The F7d section 2 Cauchy-Schwarz bound uses only normalization and the
two-sector integral structure; it gives mu<=tanh(2|s|)<1 also in this
setting, so the limiting optimized homodyne error is strictly below 1/2.
Analyticity can be weakened to sufficient vanishing/integrability; it is
not claimed necessary. The spectral zero is distinct from phase cancellation.

F7c/F7d's earlier infrared exclusion uses |C|=O(ell) and the uniform lower
bound on U_j, which do not require a phase choice. The actual F7d spectral
code retains Re and Im of the conjugate product. Therefore this specific
error is confined to the F7e approximation and its numerical extension,
not in itself a counterexample to F7d. F7d still awaits independent audit.
