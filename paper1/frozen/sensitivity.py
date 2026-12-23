"""Recheck AG04 CSV without importing either submitted verifier."""
import csv,json
import numpy as np
from scipy.special import roots_legendre,ndtr
from scipy.linalg import eigvalsh
from scipy.integrate import quad
from math import *
import os
x,w=roots_legendre(int(os.environ.get("HORIZON_ORDER","200")))
import sys
regularized='--both' in sys.argv
prefix='both_' if regularized else ''
if regularized:
    u=np.r_[log(.5)+log(1.1)*(x+1)/2,log(.55)+log(40)*(x+1)/2]
    v=np.r_[w*log(1.1)/2,w*log(40)/2]
else:
    u=log(.5)+log(44)*(x+1)/2
    v=w*log(44)/2
l=np.exp(u)
h=(6+l)*np.exp(-.25*(l-6)**2)
if regularized:h*=.5*(1-np.cos(pi*np.clip((l-.5)/.05,0,1)))
h=v*h/sqrt(2*pi*(v@h**2))
d=l[:,None]-l
du=u[:,None]-u
K=np.divide(d,du,out=np.diag(l),where=du!=0)
from functools import lru_cache
@lru_cache(maxsize=256)
def spectrum(a,b,cut,smooth):
    g=h*np.exp(-1j*l/a)
    def spec(q):
        B=np.exp(1j*q[:,None]*u)
        return np.array([B.conj()@g,B@g])
    diff=2/a*(h@(K*np.sinc(d/(pi*a)))@h)
    q0=cut/b
    mass=np.array([1-diff,1+diff])/2-abs(spec(q0*(1+x)/2))**2@(w*q0/2)
    q=q0*np.exp(log(16/q0)*(x+1)/2)
    weight=w*q*log(16/q0)/2
    m,f=spec(q)
    bose=1/np.expm1(2*pi*q)
    sq=abs(np.array([m,f]))**2
    mass+=sq@(weight*bose)
    C=(weight*np.exp(-pi*q)*(1+bose))@(m*f).conj()
    norm=mass.copy()
    noise=sq@(weight*bose*(1+bose))
    if smooth:
        # Raised cosine in Rindler amplitude from q0 to 1.1 q0.
        qt=q0*(1+.05*(1+x))
        wt=w*.05*q0
        win=.5*(1-np.cos(pi*(1+x)/2))
        mt,ft=spec(qt)
        bt=1/np.expm1(2*pi*qt)
        st=abs(np.array([mt,ft]))**2
        norm-=st@(wt*(1+bt)*(1-win**2))
        noise-=st@(wt*(1+bt)*bt*(1-win**2))
        mass-=st@(wt*(1+bt)*(1-win))
        C-=(wt*(1+bt)*(1-win)*np.exp(-pi*qt))@(mt*ft).conj()
    return mass,norm,noise,C
def recompute(a,b,r,theta,cut,smooth=False,details=False,s=3):
    mass,norm,noise,C=spectrum(a,b,cut,smooth)
    W=np.array([r*np.exp(-1j*theta),1])/sqrt(norm@[r*r,1])
    U=abs(W)**2@noise
    def block(t,p):
        return np.array([[(t+p.conjugate()).real,-(t+p.conjugate()).imag],[(t-p.conjugate()).imag,(t-p.conjugate()).real]])
    X,Y=map(block,W*mass,W*C)
    S=np.eye(2)*(1+2*U)+(cosh(2*s)-1)*(X@X.T+Y@Y.T)
    H=X@np.diag([1,-1])@Y.T
    if details:return U,S,S+sinh(2*s)*(H+H.T)
    return S,S+sinh(2*s)*(H+H.T)
def errors(S,E):
    lo,hi=eigvalsh(E,S)
    r=max(hi,1/lo)
    z=sqrt(log(r)/(r-1))
    hom=.5+ndtr(z)-ndtr(z*sqrt(r))
    lo,hi=eigvalsh(E+np.eye(2),S+np.eye(2))
    c=1/sqrt(lo*hi)
    def radial(x):
        q=cos(x)**2/lo+sin(x)**2/hi
        if (q-1)*(c-1)<=0:return min(1,c/q)
        t=log(c)/(q-1)
        return -expm1(-t)+c/q*exp(-q*t) if c>1 else -c/q*expm1(-q*t)+exp(-t)
    pts=[atan(sqrt((1/lo-1)/(1-1/hi)))] if lo<1<hi else []
    return hom,quad(radial,0,pi/2,points=pts,epsabs=1e-13,epsrel=1e-13)[0]/pi
if __name__=="__main__":
    from scipy.optimize import minimize
    import matplotlib.pyplot as plt
    fig,axes=plt.subplots(1,2,figsize=(8,2.65),layout='constrained')
    with open(prefix+'sensitivity.csv','w') as f,open(prefix+'scan.csv','w') as ff:
        out=csv.writer(f)
        out.writerow('prep case objective scale r theta sharp smooth refined_scale refined_r refined_theta refined_error'.split())
        curve=csv.writer(ff)
        curve.writerow('prep q0 sharp smooth'.split())
        for row in csv.DictReader(open('AG04/ag04_results.csv')):
            if row['record_type']!='measurement' or row['measurement']=='control' or row['detector_case'][1]!='_':continue
            a,b,r,t=map(float,[row[k] for k in ['A_prep','A_det','r','theta']])
            case=row['detector_case'][0]
            if case not in 'ABCD':continue
            for j,label in enumerate(['homodyne','heterodyne']):
                if row['measurement'] not in [label,'both']:continue
                base=np.array([b,r,t])
                idx={'A':[],'B':[1,2],'C':[0],'D':[0,1,2]}[case]
                def params(x):
                    q=base.copy()
                    q[idx]=x
                    return q
                def objective(x):
                    p=params(x)
                    if not .5<=p[0]<=200 or p[1]<0:return 1.
                    return errors(*recompute(a,*p,.5))[j]
                if idx and not regularized:
                    fit=minimize(objective,base[idx],method='Nelder-Mead',options={'xatol':1e-7,'fatol':1e-13})
                    assert fit.success
                    best=params(fit.x)
                else:best=base
                out.writerow([row['preparation'],case,label,*base,*[errors(*recompute(a,*base,.5,flag))[j] for flag in (False,True)],*best,objective(best[idx])])
                if case=='D' and j==0:
                    ax=axes[int(a<10)]
                    qs=np.geomspace(.0025,1,81)
                    vals=[[errors(*recompute(a,.5/q,r,t,.5,flag))[0] for flag in (False,True)] for q in qs]
                    for q,vv in zip(qs,vals):curve.writerow([row['preparation'],q,*vv])
                    for i,(name,col,ls) in enumerate([('Sharp','#0A6170','-'),('Smooth','#B94221','--')]):
                        ax.semilogx(qs,np.array(vals)[:,i],ls,color=col,label=name)
                    ax.set(title='Preparation '+str(a),xlabel='Lower threshold '+r'$q_0$',ylabel='Homodyne error')
                    ax.grid(alpha=.2)
                    ax.legend(frameon=False)
    fig.savefig(prefix+'sensitivity.pdf')
