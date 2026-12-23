"""CERTIFICATE CANDIDATE. Four phase cancellation roots and next-order constants.
Run: python certify_phase_zeros.py /path/to/F7d
Depends on python-flint 0.9.0, F7c quadrature error budgets, F7d grid + enclosures.
Root classification uses no grid. Grid used only for the next-order constants.
"""
import os,sys
from pathlib import Path
assert __debug__
folder=Path(sys.argv[1]).resolve(strict=True)
sys.path.insert(0,str(folder))
os.chdir(folder)
from arb_cover import A,ctx,read,Local,f
from flint import acb as C
from fractions import Fraction
ctx.prec=220
pi=A.pi()
qm=f.qmin
err=f.error
def rat(x):
    return A(x.numerator)/x.denominator
# F7c GL quadrature on v in [-log 2, log 32]. The same ellipse budget
# (max integrand <= 1e26) also covers derivative in u: additional |k|<34,
# at real u in [0,1], t=0. Tail k^1 is bounded by the stated k^8 tail.
b2=A(2).log()
nodes=[]
for j in range(480):
    z,w=A.legendre_p_root(480,j,weight=True)
    k=(2*b2+3*b2*z).exp()
    b=(6+k)*(-(k-6)**2/4).exp()
    nodes.append((k,b,3*b2*w))
K=(2*pi*(sum(b*b*w for k,b,w in nodes)+err('1e-48'))).rsqrt()
assert 0<K<1
nodes=[(k,K*b*w) for k,b,w in nodes]
padding=C(err('1e-38'),err('1e-38'))
def amp(u,derivative=False):
    terms=[(k,w*C(0,-k*u).exp()) for k,w in nodes]
    F=sum(v for _,v in terms)+padding
    if derivative:
        Fp=sum(C(0,-k)*v for k,v in terms)+padding
        return F,Fp
    return F
def G(u):
    v=amp(u)
    return (v*v).real
def Gprime(u):
    v,d=amp(u,True)
    return (2*v*d).real
def sign(b):
    return 1 if b>0 else -1 if b<0 else 0
def ball(l,r):
    return rat(l).union(rat(r))
brackets=[(Fraction(l),Fraction(r)) for l,r in [
    ('0.135','0.136'),('0.405','0.406'),('0.675','0.676'),('0.944','0.945')]]
# Sign certification outside the four nominated disjoint brackets.
# No roots are accepted merely from sampling: every closed interval is
# enclosed, or subdivided until sign-definite; unresolved branches abort.
leaves=0
def exclude(l,r,depth=0):
    global leaves
    assert depth<25
    g=G(ball(l,r))
    if sign(g):
        leaves+=1
        return
    m=(l+r)/2
    exclude(l,m,depth+1)
    exclude(m,r,depth+1)
last=Fraction(0)
for l,r in brackets:
    exclude(last,l)
    last=r
exclude(last,Fraction(1))
print('Root-free intervals certified:',leaves,flush=True)
for l,r in brackets:
    dg=Gprime(ball(l,r))
    assert sign(dg)
    sl,sr=sign(G(rat(l))),sign(G(rat(r)))
    assert sl*sr==-1
    print('Unique simple root bracket',str(l),str(r),'derivative',dg.str(12),flush=True)
    # Strictly bracket by 60 bisections. Abort if endpoint sign is ambiguous.
    for _ in range(60):
        m=(l+r)/2
        sm=sign(G(rat(m)))
        assert sm
        if sm==sl:l=m
        else:r=m
    U=ball(l,r)
    F=amp(U)
    d=(F*F).conjugate()
    c=abs(F)**2
    assert 0<c
    eps=sign(d.imag)
    assert eps
    part=int(float(U.mid())*16)
    t=32*U-2*part-1
    assert -1<t<1
    # At the certified root Re d=0 and Im d=eps*c exactly. Thus
    # divergent terms cancel in B_j and X. Tail bounds from F7e_phase_correction.
    i,j,_,_,x,y=[v[0] for v in Local(read(part),0,t).data(A(-1))]
    BA=i-eps*y+err(6*qm)
    BB=j-eps*y+err(6*qm)
    X=x+err(3*qm)
    # Spectral norm of [[2X,BB],[BA,0]] from the eigenvalues of T*T^T.
    tr=4*X*X+BA*BA+BB*BB
    rad=tr*tr-4*BA*BA*BB*BB
    assert rad>0
    coefficient=2*pi*((tr+rad.sqrt())/2).sqrt()
    assert coefficient>0
    print('u =',U.str(20),'a =',(1/U).str(20),
          'mu/(h q log(1/q)) ->',coefficient.str(14),flush=True)
print('PHASE ROOT CERTIFICATE PASS: exactly four simple roots, conditional on analytic quadrature / enclosure bounds',flush=True)
