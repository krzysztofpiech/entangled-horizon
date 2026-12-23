"""Centered one-mode fidelity via scalar Pauli coordinates (vacuum Id)."""
from flint import arb as A
import certify as f
import math
from fractions import Fraction as Q
def arb(q):
    return A(q.numerator)/q.denominator
def hull(l,r):return arb(l).union(arb(r))
def square(x):return x*x
def spectral(panel,lo,hi):
    l,r=arb(lo),arb(hi)
    # Positive diagonal spectral integrals monotone in q:
    dl=list(panel.data(l));dr=list(panel.data(r));di=list(panel.data(l.union(r)))
    ia,ib,ua,ub=[a[0].union(b[0]) for a,b in zip(dl[:4],dr[:4])]
    x,y=[a[0] for a in di[4:6]]
    assert ia>0 and ib>0
    return ia,ib,ua,ub,x,y
def covariance(data,p,root,theta):
    # S=s0 Id + sz Z + sx X; E=e0 Id + ez Z + ex X.
    ia,ib,ua,ub,x,y=data
    c2=x*x+y*y
    s0=1+2*(p*ua/ia+(1-p)*ub/ib)+f.g*(p*(ia+c2/ia)+(1-p)*(ib+c2/ib))
    co,si=theta.cos(),theta.sin()
    c2t,s2t=(2*theta).cos(),(2*theta).sin()
    sz=2*f.g*(p*(x*c2t+y*s2t)+(1-p)*x)
    sx=2*f.g*(p*(y*c2t-x*s2t)+(1-p)*y)
    scale=2*f.h*root/(ia*ib).sqrt()
    aa=(ia+ib)*x
    bb=ia*ib+x*x-y*y
    cc=2*x*y
    dd=(ia-ib)*y
    return (s0,sz,sx),(s0+scale*(aa*co-dd*si),sz+scale*(bb*co+cc*si),sx+scale*(cc*co-bb*si))
def det(v):return v[0]*v[0]-v[1]*v[1]-v[2]*v[2]
def fidelity_bound(data,p0,p1,t0,t1):
    p=hull(p0,p1)
    g=lambda a:a*(1-a)
    root=arb(min(g(p0),g(p1))).sqrt().union(arb(Q(1,4) if p0<=Q(1,2)<=p1 else max(g(p0),g(p1))).sqrt())
    t=2*A.pi()*hull(t0,t1)
    S,E=covariance(data,p,root,t)
    # Physicality supplies an independent floor for det S and det E.
    dS=max(A(1),det(S).lower());dE=max(A(1),det(E).lower())
    d=(dS-1)*(dE-1)
    D=det(tuple(x+y for x,y in zip(S,E))).upper()
    if not D>0:return None
    F=(2*((D+d).sqrt()+d.sqrt())/D).lower()
    return F
