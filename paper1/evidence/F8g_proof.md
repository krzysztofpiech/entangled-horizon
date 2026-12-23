# F8g — narrowing the free-Helstrom search domain via Gaussian fidelity
22 December 2026. Sharp a=1, s=3, equal priors, normalized single received mode;
vacuum covariance Id. Candidate analytical results and executed Arb certificates.
No Fock matrices, no access to the live Antigravity process, no manuscript edits.
All numerical bounds depend on the previously audited F7c spectral error budgets.

## 1. Sharp universal fidelity bound from relative covariance
Let S,E be real symmetric positive definite 2-by-2 centered physical
covariances, det S, det E >=1. In vacuum-Id convention use the centered
one-mode squared fidelity (Banchi, Braunstein, Pirandola 2015, Eq. 20,
as in F8_compactness.md, DOI 10.1103/PhysRevLett.115.260501):
  F=2/(sqrt(Delta+delta)-sqrt(delta)),
  Delta=det(S+E), delta=(det S-1)(det E-1).
Let lambda_1,lambda_2 be the positive generalized eigenvalues of (E,S),
x=sqrt(det S), k=sqrt(lambda_1 lambda_2), L=(1+lambda_1)(1+lambda_2),
t=1/x^2. Then det E=k^2 x^2, Delta=x^2 L, and 0<t<=min(1,k^2).
Rationalizing and dividing numerator and denominator by x^2 gives
  F(t)=2/L [ sqrt((lambda_1+t)(lambda_2+t))
                    +sqrt((1-t)(k^2-t)) ].
The geometric mean sqrt(ab) is concave on the nonnegative quadrant
(e.g. Cauchy-Schwarz proves its concavity). Both pairs of arguments
are affine in t. Thus F(t) is concave on the closed interval
[0,min(1,k^2)], including the t=0 limiting value. It is at least
the minimum of its endpoint values:
  F >= min( 4k/L, 2 min(1,k)/sqrt(L) ).                     (1)

Suppose |lambda_i-1|<=m<1, with 0<=m. Each factor
2 sqrt(lambda)/(1+lambda) is minimized on [1-m,1+m] at 1-m
(since it is invariant under lambda->1/lambda, increasing below 1,
decreasing above 1, and 1/(1-m)>=1+m). Hence
  4k/L >= 4(1-m)/(2-m)^2 >= 2(1-m)/(2-m).
For k<=1, monotonicity of lambda/(1+lambda) gives
  2k/sqrt(L)>=2(1-m)/(2-m).
For k>=1, 2/sqrt(L)>=2/(2+m)>=2(1-m)/(2-m).
Therefore
  F >= 2(1-m)/(2-m).                                      (2)
This fidelity lower bound is sharp over *all* centered one-mode
physical covariances satisfying the relative constraint: choose
E=Id, S=Id/(1-m). It does not assert attainability within the
specific Horizon receiver family, or sharpness of the subsequent
Fuchs--van de Graaf inequality. No claim of publication priority.

Fuchs--van de Graaf then gives
  P_H >= (1-sqrt(m/(2-m)))/2.                              (3)
This improves the previous elementary F8a fidelity bound
2(1-m)/(2-m+m^2). Let m be any upper bound for the previously
derived optimized relative deviation mu(q). For target T=0.22508
it is sufficient to verify m < 2 (1-2T)^2/(1+(1-2T)^2),
approximately 0.46428387967536. This one-dimensional test
excludes all p and theta simultaneously at that q.

## 2. Executed tail strip certificate (q_screen.py)
Build F7c spectral panels and use the minimum of the independently
valid envelope and exact optimized relative covariance formula
when its denominators are resolved. Partition using exact dyadic
panel endpoints. Arb comparisons enforce (3) > 0.22508 on every leaf.
Completed:
  q in [2^-34,2^-12] : 44 leaves, P_H > 0.24063956439696.
  q in [13/4,16]     : 40 leaves, P_H > 0.22813994253425.
119 total evaluations, 84 terminal leaves, 35 splits, 3.754 seconds.
Endpoint coverage checked in code. Combined with earlier F8a tails
q<2^-34 and q>16, all q in (0,2^-12] and [13/4,infinity) are excluded
relative to the rigorous free-q witness P_H<0.225071591802364.

## 3. Scalar covariance representation
Let C=X+iY, M= [[X,Y],[Y,-X]], Z=diag(1,-1), Xmat=[[0,1],[1,0]],
U=[[0,1],[-1,0]], R=cos(theta) Id+sin(theta) U.
T_j=(I_j Id+M)/sqrt(I_j), g=cosh(2s)-1, h=|sinh(2s)|.
For the normalized p in the F8f convention,
  S=s0 Id + sz Z + sx Xmat,
  s0=1+2[p U_A/I_A+(1-p)U_B/I_B]
       +g[p (I_A+|C|^2/I_A)+(1-p)(I_B+|C|^2/I_B)],
  sz+i sx=2g C [p exp(-2i theta)+(1-p)].
This follows from M^2=|C|^2 Id and R M R^T rotating its complex
traceless coordinate by exp(-2i theta).
Define
  a=(I_A+I_B)X, b=I_A I_B+X^2-Y^2, c=2XY, d=(I_A-I_B)Y.
Since Z M=X Id+Y U, M Z=X Id-Y U, and M Z M=(X^2-Y^2)Z+2XY Xmat,
  T_A Z T_B=(a Id+b Z+c Xmat+d U)/sqrt(I_A I_B).
Multiplying by R and symmetrizing cancels U. With
  v=2h sqrt(p(1-p))/sqrt(I_A I_B),
  E=S+v [(a cos(theta)-d sin(theta)) Id
         +(b cos(theta)+c sin(theta)) Z
         +(c cos(theta)-b sin(theta)) Xmat].
The code scalar_fidelity.py evaluates these coordinates directly.
The determinant of a Id+z Z+x Xmat is a^2-z^2-x^2.
At any full cell let Delta_U enclose det(S+E) from above;
let dS,dE be lower bounds on det S,det E, each at least 1 by
physicality. Then delta_L=(dS-1)(dE-1)>=0 and
  F >= 2*(sqrt(Delta_U+delta_L)+sqrt(delta_L))/Delta_U.      (4)
This follows from monotonicity of sqrt(Delta+delta)-sqrt(delta)
in Delta (increasing) and delta (decreasing).
Separate endpoint bounds for I_A,I_B,U_A,U_B are permissible
because each is nonnegative-integrand tail integral, decreasing in q.
Re C and Im C use direct interval panel enclosures, not assumed monotonic.
For p in [0,1], enclose sqrt(p(1-p)) with exact rational endpoint
values and the maximum at 1/2 if present; normalized phase t=theta/(2pi)
lies in [0,1]. This avoids undefined square roots from interval inflation
at the endpoints.

40 random point comparisons against the previously used matrix code
all overlapped in interval entries (not sufficient on their own
to prove the identity; its algebraic derivation is above).

## 4. Bounded three-variable trial with (4)
strip_screen.py explores additional IR [2^-12,1/256] and UV [5/4,13/4]
strips using normalized p and phase, relative screening when available,
otherwise scalar fidelity. Trial budget 100000 evaluations per strip;
both runs terminated at that limit, no complete additional UV root.

IR: first 3 adjacent entire slabs [1/4096,3/8192], [3/8192,1/2048],
[1/2048,3/4096], times all p and theta, certified. 30409 terminal
leaves in these 3 roots; subsequent root incomplete.
IR totals: 49999 certified leaves (49419 via scalar fidelity and 580
via relative screening), 50001 splits, 6 pending cells within current
root and 4 unstarted roots; 9.16 seconds.
UV totals: 49995 leaves (48355 scalar, 1640 relative), 50005 splits,
11 pending cells within current root, 3 unstarted. No extension of
certified UV boundary. 9.13 seconds. These partial leaves are not a
certificate for the whole UV strip.
Replayed ALL 200000 opcodes with fresh Arb evaluations and exact
partition reconstruction, verifying every certified leaf, remaining
queue, and completed-root identities. IR replay min bound over 3
completed roots >0.22508007435160; UV bound >0.22508037563220
over visited certified leaves only. Times about 6.5 seconds per strip.
The compact topology gzip files store each exact subdivision axis
and certificate type in preorder, not rounded floating endpoints.
The replay reconstructs all rational boxes from prescribed roots,
recomputes the inequalities and compares the pending queue.
Original JSONL journals are bulky temporary scratch artifacts; their
hashes are retained in *_replay_result.json. Compact topology, summaries,
code and log suffice to regenerate/recheck all 200000 evaluations.
The trial uses a simple subdivision heuristic; it is not optimized.
The new scalar formula is cheaper than constructing Fock matrices,
but its interval enclosures remain conservative.

## 5. Current certified domain for global free-q optimization
Conditional on F7c, F8a and the present elementary and interval proofs:
  every global Helstrom minimizer lies strictly in
      (3/4096,13/4) × (0,1) × S^1.
This combines the complete IR extension from the 3 roots, q-only UV
certificate and previous physical endpoint/tail exclusions. There
exists a separately certified free-q witness below target; the
manuscript is unchanged. The logarithmic q-span is reduced from
log10(16*2^34)≈11.44 decades to log10((13/4)/(3/4096))≈3.65 decades.
This reduction of the search domain does not establish a global value,
a unique optimizer, or the result of Antigravity's q_h slab.
A faster 3D screen with centered sensitivity and/or F8f may narrow
it further after independent review. Avoid interpreting evaluation
counts or reduction in logarithmic span as measured speedup.

## 6. Reproduction
Use unchanged F7c certify.py, prep.csv and PROOF.md, python-flint 0.9.0,
Python 3.12.16; matrix comparison additionally uses F8f check_remainder.py.
Run without -O, with relevant folders on PYTHONPATH:
  python q_screen.py
  python verify_scalar.py
  python replay_strip.py IR
  python replay_strip.py UV
The replay does not require the original raw JSONL journals.
To reproduce the original exploration rather than replay, use fresh
output directory and run strip_screen.py --strip IR --seconds 25
--max-cells 100000 (similarly UV). Both archived trials reached the
cell limit rather than wall limit. Their topology includes unfinished
roots; never interpret partial output as complete coverage.
