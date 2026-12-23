"""Numerical cross-check of Tables III and IV. Run python controls.py with NumPy and SciPy.
No manuscript software is imported. Input D settings are decimals from Horizon_F7c/prep.csv.
All results are floating point. The photon tail indicator excludes numerical arithmetic error.
"""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
os.environ['OMP_NUM_THREADS']='1'
os.environ['MKL_NUM_THREADS']='1'
from math import pi, log, exp, sqrt, cos, sin, erf, erfc
import numpy as np, scipy, platform
from scipy.special import roots_legendre
from scipy.integrate import quad
from scipy.linalg import eigvalsh
from functools import lru_cache

# a, q, r, theta, rounded Helstrom, rounded heterodyne, rounded homodyne for
# sharp/R/M/both. No q-band sample is substituted for a detector setting.
rows=[
    ("SRC A",38.7005,.5/38.7005,1.,0.,.138656,.163237,[.141363,.139567,.141361,.139565]),
    ("SRC Api",38.7005,.5/38.7005,1.,pi,.101005,.123577,[.102727]),
    ("SRC D",38.7005,.09407062743785277,1.078151427780765,3.1708668413910015,
    .070236,.109565,[.071383,.071257,.071383,.071257]),
    ("L1 A",4.7890625,.5/4.7890625,1.,0.,.297446,.301024,[.304528,.305193,.304525,.305190]),
    ("L1 D",4.7890625,.10196846215619525,1.8091658409370939,5.768704205413953,
    .078124,.117476,[.079408,.079320,.079407,.079319])]
I=np.eye(2)
Z=np.diag([1.,-1.])
def window(x):
    return .5-.5*np.cos(pi*np.clip(x,0.,1.))
def panels(n,edges):
    x,w=roots_legendre(n)
    d=np.diff(edges)[:,None]/2
    return (np.asarray(edges[:-1])[:,None]+(1+x)*d).ravel(),(d*w).ravel()
@lru_cache(None)
def prep(a,mt,n):
    k,wt=panels(n,[.5,.55,1.,2.,4.,8.,12.,16.,24.])
    H=(k+6)*np.exp(-(k-6)**2/4)
    if mt: H*=window((k-.5)/.05)
    amp=H*(wt/k)/sqrt(2*pi*np.sum(H*H*wt/k))
    v=np.log(k)
    dk=(k[:,None]-k[None,:])/a
    dv=v[:,None]-v[None,:]
    quotient=np.divide(np.sin(dk),dv,out=np.diag(k/a),where=dv!=0.)
    diff=2*amp@quotient@amp
    def spectral(t):
        return np.exp(1j*t[:,None]*v) @ (amp*np.exp(-1j*k/a))
    return np.array([1-diff,1+diff])/2,spectral
def mode(a,q,r,theta,rt,mt,n):
    total,f=prep(a,mt,n)
    t0,w0=panels(n,[0.,q])
    bare=total-np.abs(np.stack([f(-t0),f(t0)]))**2@w0
    cuts=[q,1.1*q]
    while cuts[-1]<12: cuts.append(2*cuts[-1])
    cuts.append(24.)
    t,w=panels(n,cuts)
    FA,FB=f(-t),f(t)
    b=1/np.expm1(2*pi*t)
    R=window((t/q-1)/.1) if rt else np.ones_like(t)
    spectra=np.abs(np.stack([FA,FB]))**2
    # Add and subtract just the bare contribution on [q,infinity).
    overlap=bare+spectra@(w*((1+b)*R-1))
    norm=bare+spectra@(w*((1+b)*R*R-1))
    noise=spectra@(w*R*R*b*(1+b))
    C=np.sum((FA*FB).conjugate()*w*R*np.exp(-pi*t)*(1+b))
    J=np.array([[C.real,C.imag],[C.imag,-C.real]])
    scale=norm[0]*r*r+norm[1]
    nu=(noise[0]*r*r+noise[1])/scale
    A=r*np.array([[cos(theta),sin(theta)],[-sin(theta),cos(theta)]])@(overlap[0]*I+J)
    B=overlap[1]*I+J
    S=(1+2*nu)*I+(np.cosh(6)-1)*(A@A.T+B@B.T)/scale
    E=S+np.sinh(6)*(A@Z@B.T+B@Z@A.T)/scale
    return nu,S,E

def hom(v):
    R=max(v[1],1/v[0]); t=sqrt(log(R)/(2*(R-1)))
    return (1+erf(t)-erf(t*sqrt(R)))/2
def het(v):
    # For independent standard normals X,Y, compute Pr(a X²+b Y²>c).
    # Avoid reducing in polar coordinates as in the submitted calculation.
    def above(a,b,c):
        if abs(a)>abs(b): a,b=b,a
        cut=[sqrt(c/a)] if a!=0 and 0<c/a<144 else []
        def density(x):
            z=(c-a*x*x)/b
            r=sqrt(max(z,0)/2)
            cond=erfc(r) if b>0 else erf(r)
            return sqrt(2/pi)*exp(-x*x/2)*cond
        return quad(density,0,12,points=cut,epsabs=1e-12,epsrel=1e-12)[0]
    c=log(np.prod(v))
    return (above(*(1-1/v),c)+above(*(1-v),-c))/2

def pair(S,E):
    # A common determinant-one congruence diagonalizes both. Equalize the
    # larger variance in each coordinate for smaller photon truncations.
    a,b=eigvalsh(E,S)
    T=sqrt(np.linalg.det(S)*max(1.,a)*max(1.,b))
    x=T/max(1.,a); y=T/max(1.,b)
    return T,(x,y),(a*x,b*y)
def density(x,y,N):
    den=(x+1)*(y+1)
    v=(x*y-1)/den; z=(x-y)/den
    sq=np.sqrt(np.arange(N))
    out=np.zeros((N,N)); out[0,0]=2/sqrt(den)
    for i in range(1,N):
        j=i%2
        if i>1: out[i,j:i:2]=z*sq[i-1]*out[i-2,j:i:2]
        j=1 if i%2 else 2
        out[i,j:i+1:2]+=v*sq[j:i+1:2]*out[i-1,j-1:i:2]
        out[i,i%2:i+1:2]/=sq[i]
        # Finish the diagonal with M[i-2,i] = M[i,i-2] computed on this row.
        if i>1: out[i,i]+=z*sq[i-1]*out[i,i-2]/sq[i]
    assert abs(np.trace(out)-1)<1e-10
    return out
def hel(x,y,N):
    # SciPy's symmetric eigenvalue driver reads only the lower triangle.
    D=density(*x,N)-density(*y,N)
    p=.5
    for j in (0,1):
        p-=np.sum(abs(eigvalsh(D[j::2,j::2],lower=True,check_finite=False)))/4
    return p
def tail(pair,N,T):
    z=1+1.94/(T-1)
    x,y=pair
    assert x>0 and y>0 and abs((x-1)*z)<x+1 and abs((y-1)*z)<y+1
    return 2*exp(-N*log(z))/sqrt((x+1-(x-1)*z)*(y+1-(y-1)*z))
if __name__=="__main__":
    print(platform.python_version(),np.__version__,scipy.__version__)
    print("Floating point. Sharp, R, M, both where applicable. Settings in source.")
    for name,a,q,r,theta,hp,ht,expected in rows:
        print(name)
        for k,hom_ref in enumerate(expected):
            vals=[]
            for n in (24,40):
                nu,S,E=mode(a,q,r,theta,k%2,k//2,n)
                vals.append(hom(eigvalsh(E,S)))
            print(k,"hom",*vals,"change",abs(vals[1]-vals[0]))
            assert abs(vals[1]-hom_ref)<.5e-6
            if k: continue
            h=het(eigvalsh(E+I,S+I))
            T,x,y=pair(S,E)
            print("nU",nu,"heterodyne",h,"diagonal S,E",x,y,flush=True)
            assert abs(h-ht)<.5e-6
            N=int(2*np.ceil(19*T/2))
            corr=sum(sqrt(tail(V,N,T))/2 for V in [x,y])
            pv=hel(x,y,N)
            print("Fock K",N,"Helstrom",pv,"gentle tail indicator",corr,flush=True)
            assert abs(pv-hp)+corr<.5e-6
    print("PASS for 16 tapered-control entries and all 15 Table III entries, to the digits printed.")
