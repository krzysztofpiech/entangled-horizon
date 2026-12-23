"""Numerical cross-check of Eqs. (1)–(14). Python, NumPy, SciPy.
This diagnostic uses our separate quadrature in threshold/controls.py.
Compare the singular-vector prescription with direct complex overlap
substitution and the 4D generalized eigenproblem. No interval claims.
"""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"threshold"))
from controls import prep, panels, mode
from scipy.linalg import block_diag,eigvalsh
from scipy.special import ndtr
import numpy as np
from math import *
E2=np.eye(2)
Z=np.diag([1.,-1.])
def T(t,z):
    return np.array([[(t+z).real,-(t-z).imag],[(t+z).imag,(t-z).real]])
def invsqrt(U):
    l,v=np.linalg.eigh(U)
    return (v/np.sqrt(l))@v.T
def calc(a,q,s):
    g=cosh(2*s)-1; h=sinh(2*s)
    m,f=prep(a,False,40)
    v,w=panels(40,[0.,q])
    t,z=panels(40,np.geomspace(q,24,24))
    y=np.stack([f(-t),f(t)])
    b=1/np.expm1(2*pi*t)
    I=m-abs(np.stack([f(-v),f(v)]))**2@w+abs(y)**2@(z*b)
    U=abs(y)**2@(z*b*(1+b))
    C=(y[0]*y[1]).conj()@(z/(2*np.sinh(pi*t)))
    A,B=[T(i,C)/sqrt(i) for i in I]
    S1,S2=[(1+2*u/i)*E2+g*X@X.T for u,i,X in zip(U,I,[A,B])]
    V=h*A@Z@B.T
    S4=block_diag(S1,S2)
    E4=S4+np.block([[np.zeros((2,2)),V],[V.T,np.zeros((2,2))]])
    K=invsqrt(S1)@V@invsqrt(S2)
    l,d,r=np.linalg.svd(K)
    mu=d[0]
    assert mu<=tanh(2*abs(s))+1e-13
    assert np.allclose(eigvalsh(E4,S4),[1-mu,1-d[1],1+d[1],1+mu],rtol=0,atol=2e-13)
    for sign in (-1,1):
        x=sign*invsqrt(S1)@l[:,0]
        y=invsqrt(S2)@r[0,:]
        p=x@x/(x@x+y@y)
        theta=atan2(x[1],x[0])-atan2(y[1],y[0])
        w=y/np.linalg.norm(y)
        r0=sqrt(p/(1-p)*I[1]/I[0])
        scale=sqrt(r0*r0*I[0]+I[1])
        a0=r0*np.exp(-1j*theta)/scale
        R=T(a0*I[0],a0*C); B0=T(I[1]/scale,C/scale)
        nU=(r0*r0*U[0]+U[1])/scale**2
        S=(1+2*nU)*E2+g*(R@R.T+B0@B0.T)
        E=S+h*(R@Z@B0.T+B0@Z@R.T)
        lam=w@E@w/(w@S@w)
        assert np.linalg.det(E)>1-1e-10 and np.linalg.det(S)>1-1e-10
        assert abs(lam-1-sign*mu)<2e-13
        if sign==-1:
            t=sqrt(-log1p(-mu)*(1-mu)/mu) if mu else 1
            ph=.5+ndtr(t)-ndtr(t/sqrt(1-mu))
            print("a,q,s",a,q,s,"mu",mu,"p",p,"theta mod 2pi",theta%(2*pi),"r",r0,"Ph",ph)
for a,q in [(1.,.08622642490199523),(38.7005,.0940705650878699),(4.7890625,.1019684853440134),(7.3853202964,.01),(np.inf,.2)]:
    for s in [3.,-3.,.5,0.]:calc(a,q,s)
print("PASS: 20 settings, both extrema and the generalized spectrum")
