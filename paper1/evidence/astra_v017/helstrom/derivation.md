# Independent checks of Proposition 4 and the two witnesses

These checks concern the prescribed sharp family at \(a=1,s=3\). They do not attempt the full homodyne-interval comparison or any global Helstrom search.

Run `OPENBLAS_NUM_THREADS=1 python -u check.py` from this folder with the Python packages whose versions are in the first line of `check.log` (Python, python-flint, NumPy, SciPy). Run `python records.py /path/to/unpacked-review` for the separate exact arithmetic check of the four supplied JSON records, with the path pointing to the directory containing `evidence/`. The latter check takes the reported enclosures as inputs. Neither calculation uses the author's source code. The first is a new ball-arithmetic calculation with the following analytic error allowances. It is not a formal proof in a theorem prover.

## Spectral enclosures

Write \(x=e^v\), \(H_0=(6+x)e^{-(x-6)^2/4}\). Work first with \(v\) from \(-\log 2\) to \(\log 26\), an interval of length below 4. In any subinterval with center \(c\), half-width \(h\) and a complex disk of radius \(r>h\) around \(c\), a holomorphic integrand bounded by \(M\) on that disk has \(n\)-node Gauss-Legendre integral error bounded by
\[
 2(2h)M (h/r)^{2n}/(1-h/r).
\]
Indeed, use the Taylor polynomial of degree \(2n-1\), Cauchy's coefficient bound and positivity of all quadrature weights with sum \(2h\). The same proof in each variable of the double integral, telescoping the difference, gives twice this factor, with interval length replaced by area. Only one variable needs to be complex at a time.

The \(v\) integrals use 20 equal panels of order 32 and \(r=1/2\), hence \(h/r<1/5\). In those disks \(|x|<43\), \(|\Im x|<0.547\Re x\). In particular
\[
 |H_0|e^{|\Im x|} \le 50\exp[-9+3.547\Re x-(1-.547^2)(\Re x)^2/4]<50e^9.
\]
This controls the normalization integral, the first absolute mass of the real positive envelope and the Fourier integrals for real \(|t|\le20\), since \(|e^{itv}|\le e^{10}\). For the mass difference use Appendix B's sine kernel. The difference quotient of the exponential in the complex variable is bounded by 43 along the straight segment, and \(|\sin z/z|\le e^{|\Im z|}\) by the integral of the cosine. Thus \(M=10^{13}\) works for all these integrands, including \(H_0(v)H_0(w)\sin(x-e^w)/(v-w)\) with the diagonal continued by analyticity. Evaluate the latter before multiplying by \(2K_H^2\).

For \(x=26+y\), \(y\ge0\), the real Gaussian is bounded by \(e^{-100-10y}\). The integrals beyond 26 of \(H_0\), \(xH_0\), and \(H_0^2\), with measure \(dx/x\), are each below \(10^{-42}\) by this elementary bound (use \((6+x)/x<1.25\)). The sine kernel on real arguments has modulus at most \(x+e^w\). On the retained interval the unnormalized zeroth and first moments are at most \(4\cdot32\) and \(4\cdot32\cdot26\). Together these imply a double tail below \(10^{-38}\). Thus one may add \(10^{-28}\) as an absolute error to each unnormalized integral, also to each real component of the normalized Fourier amplitudes since the enclosed \(K_H<0.1\). The program computes \(K_H\) from the independently integrated square, obtains the two unweighted half-masses by Parseval and the mass difference, and subtracts the low-frequency mass before restoring the thermal contribution.

In \(t\) use order 60, \(r=2h\le1\). Integrate the low nonthermal mass from 0 to \(q\) in equal panels of length below one. For the thermal terms use panels \([b,2b]\) from \(q\), clipping the last at 1, then unit panels to 20. The needed thermal evaluations have \(q\ge q_0=3/4096\). The real part in their disks is at least \(q_0/2\), so \(|b(t)|<435\). Continue conjugated amplitudes as \(\overline{F(\overline{t})}\) with the required sign of the argument. For \(|\Im t|\le1\) every such amplitude is bounded by 27 using \(\max(x,1/x)\le26\) on the retained range, the preceding real tail estimate and \(\int H<0.9\). Consequently all the \(t\) integrands are bounded by \(10^9\). Above 20, Parseval and \(2|F_AF_B|\le |F_A|^2+|F_B|^2\) bound the omitted thermal and cross integrals separately by \(10^{-26}\). The absolute allowance \(10^{-24}\) more than covers Gauss-Legendre error and the tail. Arb propagates the errors in the Fourier samples and all rounding errors separately.

## Entire exterior via two endpoint calculations

For \(0<q\le q_0\) set \(L=\log(q_0/q)\). The computation at \(q_0\) gives \(I_A<.036\), \(.99<I_B<1\), \(U_j>.54\), \(|C|<.019\), and \(.130<|F(0)|<.131\). By \(\int |v|H<4\) from the preceding integrals, \(.126<|F_j(t)|<.134\) for \(0\le t\le q_0\). Since \(1+b\le 1+1/(2\pi t)\), \(1/(2\sinh\pi t)\le1/(2\pi t)\), and \(4\sinh^2(\pi t)\le40t^2\), integration gives
\[
 I_A\le.036+.003L,\quad .99<I_B\le1+.003L,\quad
 |C|\le.019+.003L,\quad U_j\ge .54 e^L.
\]
For the last inequality use \(.126^2/(40q_0)>.54\). In Theorem 1,
\[
 t_A\le (.055+.006L)^2/(1.08 e^L)\le .055^2/1.08,\qquad t_B\le1.
\]
The middle expression decreases on \(L\ge0\), so \(\mu\le h\sqrt{t_A/[(1+gt_A)(1+g)]}<.61\).

Both sector matrices exceed \(30\mathbb I\) in the positive-definite ordering. For A use the noise term \(1+1.08e^L/(.036+.003L)\). For B and \(L>4\) use \(1+1.08e^L/(1+.003L)\). These bounds increase with \(L\). For B and \(L\le4\) the term \(g(I_B-|C|)^2/I_B\) suffices since \(I_B-|C|>.959\) and \(I_B\le1.012\). The received \(S\), a convex combination after rotation, therefore obeys \(t=1/\det S<1/900\).

In Appendix F both generalized eigenvalues are at least .39 and at most 1.61, so \(k^2\ge.39^2\). The first radical in the rationalized expression is at least \(k\), the second at least \(k(1-t/.39^2)\). Use the manuscript's elementary bound on \(4k/L_\lambda\) to conclude
\[
 F\ge \frac{4(.39)}{1.39^2}\left(1-\frac{1}{900\cdot .39^2}\right)>.8015.
\]
The implied error exceeds .27724 on the entire infrared exterior by the unrounded calculation. The separate very small threshold row in Appendix F also follows from the manuscript's \(\mu<.046\) in Appendix C.

For \(q\ge q_1=13/4\) set \(z=e^{-\pi q_1}\). Enclose the unweighted tails \(J_j=\int_{q_1}^\infty |F_j|^2\). By monotonicity, \(I_j(q)\le J_j/(1-z^2)\). Cauchy-Schwarz as in Theorem 1 yields
\[
 t_A\le(\sqrt{J_A}+z\sqrt{J_B})^2/(1-z^2),\quad t_B\le1.
\]
The resulting deviation bound and Appendix F give \(P_H>.23101\). Repeating at 16 verifies the stricter final table row. This is an independent proof of the exterior exclusion using the same analytic covariance model. No original three-dimensional topology is needed for this route.

## Pointwise trace norms and checks of displayed precisions

For positive \(S,E\), write \(l\le h'\) for the generalized eigenvalues of \((E,S)\), determined from \((\det(S+E)-\det S-\det E)/\det S\) and \(\det E/\det S\). Set \(X=\sqrt{h'\det S}\), \(Y=X/h'\). Whitening \(S\), diagonalizing the second matrix by a proper rotation, then scaling by \(\mathrm{diag}(\sqrt X,\sqrt Y)\) gives a joint congruence with determinant one. It is symplectic in two dimensions, so preserves trace distances. The new variances are \((X,Y)\) and \((Xl,Yh')\). This choice avoids phase rotations of Fock entries. The recurrence follows by differentiating
\[
 M_{00}\exp[z(u^2+v^2)/2+v_0uv]
\]
with \(v_0\) the scalar called \(v\) in Appendix E and the usual square-root factorial factors for the coefficients.

For each parity block of the projected difference \(A\) at cutoff 320, a floating-point eigensolver only proposes a symmetric matrix \(B\) approximating its sign. Take the symmetric polynomial \(W=(3B-B^3)/2\), then divide by \(\sqrt{1+\|W^2-I\|_F}\) to get a contraction. The latter operations and trace pairing use Arb intervals. Extending by zero gives a lower bound on the full trace norm and an upper bound on the error without a photon tail penalty. These test operators are independent of the two supplied certificate constructions.

For a two-sided check at the tabulated decimal settings, use cutoff 512 and approximate eigenpairs \((w_j,Q_j)\) of each truncated block. Independently of orthogonality or accuracy,
\[
 \|A\|_1\le\sum_j |w_j|\|Q_j\|^2+\sqrt{n}\left\|A-\sum_j w_j Q_jQ_j^T\right\|_F
\]
for a block of size \(n\). Evaluate this entire expression in Arb with the proposed binary floats. The unnormalized compression has full-space trace norm error at most \(2(\sqrt{\delta_S}+\sqrt{\delta_E})\) by gentle projection. Use the actual transformed variances and the Appendix E generating function at 1.11, with the convergence condition checked before use. For the fixed row these checks concern the displayed rounded setting. They do not optimize the coordinates or equate the displayed decimal threshold with the exact homodyne optimum.
