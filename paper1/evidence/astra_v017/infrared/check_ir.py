"""Independent floating-point checks of Sec. V, Appendix D and Figs. 4–5.
Run: python check_ir.py /path/to/unpacked/package
Requires NumPy and SciPy. No modules from the manuscript package used.
"""
import os
for key in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):
    os.environ[key]='1'
import sys, csv
from pathlib import Path
import numpy as np
from numpy import pi
import scipy
from scipy.special import roots_legendre
from scipy.optimize import brentq

def table(name):
    with open(Path(sys.argv[1])/'data'/(name+'.csv'),encoding='utf-8-sig') as f:
        return [{k:float(v) for k,v in row.items()} for row in csv.DictReader(f)]

def quadgrid(ends,n):
    x,w=roots_legendre(n)
    ends=np.asarray(ends)
    a,b=ends[:-1,None],ends[1:,None]
    return (((a+b)+(b-a)*x)/2).ravel(), ((b-a)*w/2).ravel()

def setup(n):
    global x,v,H,dv
    x,w=quadgrid([.5,1.25,2.5,5,8,11,14,18,24],n)
    v=np.log(x)
    dv=w/x
    H=(6+x)*np.exp(-(x-6)**2/4)
    H=H/np.sqrt(2*pi*dv@H**2)

def fdf(u):
    v0=H*dv*np.exp(-1j*u*x)
    return sum(v0),sum(-1j*x*v0)
def G(u):
    return (fdf(u)[0]**2).real

def ray_masses(u):
    # Hilbert transform identity (Appendix B) for the nonthermal parts.
    diff_x=x[:,None]-x
    diff_v=v[:,None]-v
    np.fill_diagonal(diff_v,1.)
    core=np.sin(u*diff_x)/diff_v
    np.fill_diagonal(core,u*x)
    delta=2*(H*dv)@core@(H*dv)
    return np.array([1-delta,1+delta])/2

def spectra(t,u):
    carrier=H*dv*np.exp(-1j*u*x)
    p=np.exp(1j*t[:,None]*v)
    F=np.array([p.conj()@carrier,p@carrier])
    return np.abs(F)**2,(F[0]*F[1]).conj()

def residuals(u,n):
    z,dz=fdf(u)
    t,w=quadgrid([0,.125,.25,.5,1,2,4,8,12,18],n)
    f2,cc=spectra(t,u)
    sub=np.where(t<1,1/(2*pi*t),0.)
    a=ray_masses(u)+(f2/np.expm1(2*pi*t)-abs(z)**2*sub)@w
    c1=(cc/(2*np.sinh(pi*t))-(z**2).conjugate()*sub)@w
    eps=np.sign((z**2).conjugate().imag)
    A,B=a-eps*c1.imag
    return (2*z*dz).real,np.array([[2*c1.real,B],[A,0.]])

def scaled_mu(u,n_pow,n):
    # Independent finite-q integrals. Take t=exp(z), keep q*U scaled.
    # No extrapolation, no insertion of leading IR coefficients.
    q=2.**(-int(n_pow))
    ell=n_pow*np.log(2.)
    end=np.log(18.)
    z,dz=quadgrid(np.linspace(-ell,end,1+int(np.ceil((ell+end)/2.5))),n)
    t=np.exp(z)
    f2,cc=spectra(t,u)
    small,ws=quadgrid([0,q],n)
    I=ray_masses(u)-spectra(small,u)[0]@ws+f2@(dz*t/np.expm1(2*pi*t))
    x0=t/(2*np.sinh(pi*t))
    C=cc@(x0*dz)
    qU=f2@((q/t)*x0*x0*dz)
    J=np.array([[C.real,C.imag],[C.imag,-C.real]])
    Y=[]
    for ij,uj in zip(I,qU):
        # Matrix Y_j=S_j^(-1/2) T_j / sqrt(q) with squeezing s=3.
        e,O=np.linalg.eigh(ij*np.eye(2)+J)
        Y.append((O*(e/np.sqrt(q*ij+2*uj+q*(np.cosh(6)-1)*e**2)))@O.T)
    return np.linalg.norm(Y[0]@np.diag([1.,-1.])@Y[1],2)/(2*ell)

if __name__=='__main__':
    print('Python',sys.version.split()[0],'NumPy',np.__version__,'SciPy',scipy.__version__)
    roots=table('phase_zeros_independent')
    profile=table('crossover_profile_root1')
    scan=table('uniform_two_sided_scan')
    for n in (24,36):
        setup(n)
        print('order',n,'per panel')
        dG=max(abs(G(r['u'])-r['G']) for r in scan)
        print('max abs G difference across',len(scan),'samples',float(dG))
        assert dG<1e-12
        for j,(r,l) in enumerate(zip(roots,[.135,.405,.675,.944])):
            u=brentq(G,l,l+.001,xtol=1.e-16)
            gp,N=residuals(u,n)
            coeff=2*pi*np.linalg.norm(N,2)
            print('root %.15f  a %.12f  Gprime %.12f   2pi||N|| %.12f'%(u,1/u,gp,coeff))
            assert abs(u-r['u_i'])<1e-13 and abs(gp-r['G_prime_ui'])<1e-12
            assert abs(coeff-r['coeff_2pi_normN'])<1e-11
            if j==0:u1,der,R=u,gp,N
        diffs=[]
        for r in profile:
            xi=r['xi']
            n_pow=int(r['n_pow'])
            u=u1+xi/(n_pow*np.log(2))
            y=scaled_mu(u,n_pow,n)
            target=np.linalg.norm(np.diag([xi*der,0.])+pi*R,2)
            diffs.append([abs(u-r['u_q']),abs(y-r['obs_mu_over_2hqell']),abs(target-r['pred_eq2'])])
            if n==36:print('xi % .12g   n %4d   scaled %.12f   limit %.12f'%(xi,n_pow,y,target))
        print('max abs diffs u,scaled,limit across',len(profile),'records',np.max(diffs,axis=0))
        assert np.max(diffs)<2e-10
    print('PASS: floating-point diagnostics only.')
