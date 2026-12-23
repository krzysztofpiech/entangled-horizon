# Paper 1 — analytical count of phase zeros (Codex X proposal, independently checked)
Date: 2026-12-22. Working note for the next manuscript revision; no modification to v0.12/v0.13. Based on reviewer_X_codex_paper1_v012_review_v01.md §4, with deliberately looser rational constants to simplify rigorous inequalities and possible formalization.

## Lemma (analytical phase-zero count)
For the preparation family in Eqs. (5)–(7) with u in [0,1], G(u)=Re(F_u(0)^2) has exactly four simple zeros in (0,1).

Write z=e^v−6, a=11/2, and
```tex
B(u)=e^{6iu}F_u(0)/K_H
=\int_{-a}^{\infty}\left(2-\frac{z}{6+z}\right)e^{-z^2/4-iuz}\,dz,
\qquad A(u)=4\sqrt\pi e^{-u^2}.
```
A is the transform of 2 times the full-line Gaussian. Its minimum on [0,1] is 4√π/e>2.6. Use |z/(6+z)| and denominator lower bounds 6,4,2,1/2 on [0,∞), [-2,0], [-4,-2], [-a,-4], respectively, and the Gaussian-tail bound ∫_a^∞ e^{-x²/4} dx ≤ (2/a)e^{-a²/4}. Consequently
```tex
|B-A|\le E:=\frac13+\frac{1-e^{-1}}2
+(e^{-1}-e^{-4})+4e^{-4}+\frac4a e^{-a^2/4}.
```
The exact expression is smaller than 1.1 using only 2.7<e<2.72, e^{-1}<0.371, e^{-4}<0.019, e^{-a²/4}<0.001 (a²/4>7 and 2.7^7>1000); E=5/6+e^{-1}/2+3e^{-4}+(4/a)e^{-a²/4}. The A bound follows from π>3.14, √π>1.77, e<2.72. No floating-point integration is needed. Thus Re B>0, |B|>1.5, and the angular radius of the disk |B-A|≤E gives |arg B|<0.45: sin(0.45) ≥ 0.45−0.45³/6 > 1.1/2.6.

Define
```tex
D(u)=i e^{6iu}\partial_uF_u(0)/K_H
=\int_{-a}^{\infty}(12+z)e^{-z^2/4-iuz}\,dz.
```
Differentiation under the absolutely integrable Gaussian envelope is legitimate. The full-line integral equals (6−iu)A by differentiation of the Gaussian transform. The omitted negative tail has absolute value ≤ ∫_a^∞(12+x)e^{-x²/4}dx ≤ (24/a+2)e^{-a²/4}<0.007. Therefore
```tex
\Re(D\overline B)
\ge 6 A^2-\sqrt{37}A E-0.007(A+E)
>6A^2-6.1(1.1)A-0.007(A+1.1)>0 .
```
Last inequality: A≥2.6, the polynomial is strictly positive at 2.6 and increasing thereafter (in exact rational arithmetic). A continuous phase of F_u(0) is φ(u)=−6u+arg B(u), with φ(0)=0 since the Fourier integral at u=0 is positive. Since F'/F=−iD/B,
```tex
\phi'(u)=-\Re(D/B)<0.
```
At u=1, −6.45<φ(1)<−5.55. Using e.g. 3.14<π<22/7, −9π/4<−6.45 and −5.55<−7π/4. The strictly decreasing phase crosses −π/4,−3π/4,−5π/4,−7π/4 each exactly once and no other zero of cos(2φ). Since c(u)=|F_u(0)|²>0,
```tex
G(u)=c(u)\cos(2\phi(u)),\qquad
G'(u_i)=-2c(u_i)\sin(2\phi(u_i))\phi'(u_i)\ne0.
```
All four roots are simple. This proves their exact count analytically. Retain the existing Arb isolation for sharp numerical root locations, G' values, and coefficient calculations, not as the only evidence for the count.

## Explicit nonzero infrared coefficient
At a phase zero the existing proof gives
```tex
B_A+B_B\ge\int_0^\infty (1+b)(1-e^{-\pi t})(|F_A|^2+|F_B|^2)\,dt .
```
Since (1+b)(1-e^{-πt})=1/(1+e^{-πt})≥1/2 for t>0 and ∫_0^∞(|F_A|²+|F_B|²)dt=1 by Parseval, B_A+B_B≥1/2. In the orthonormal (v,k) basis these are the two off-diagonal entries of N (possibly signed); hence ||N||_2 ≥ max(|B_A|,|B_B|) ≥ (B_A+B_B)/2 ≥1/4. In consequence 2π||N||_2 ≥ π/2 and at every root the coefficient of q log(1/q) in μ is at least πh/2 (h=|sinh(2s)|>0). No change to numerical coefficients.

## Review and next steps
The more precise decimal bounds in Codex §4 are also consistent with quick scalar evaluation: E=1.072597843..., A_min=2.608197329..., arcsin(1.074/A_min)=.424405021..., D_tail bound=.00330638434..., Re(DBbar) expression at A_min>23.76. They need no re-integration. The rationally looser bounds above avoid reliance on rounded numerical evaluations. This is a working mathematical argument, not yet a Lean-checked proof. Formalization can target scalar phase/counting implications and norm inequality with analytic hypotheses; full complex integration formalization is a separate task. Check exact match with notation and phase conventions (d=conj F², real part unchanged) at next manuscript revision. Credit Codex's proposal appropriately in the project log/AI disclosure; author decides final wording. No new research scope or costly computation.
