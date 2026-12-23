"""Rigorous check of corner lower bounds, uniformly over q_h slab.
Uses independent F7c spectral enclosures; Arb encloses all density entries,
trace-norm residuals, and Chernoff tails. Floating eigensolutions are only
untrusted witnesses for a trace-norm inequality, never treated as exact.
"""
import os
for k in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[k]='1'
import numpy as np
from scipy.linalg import eigh
from scipy.optimize import minimize_scalar
from flint import arb as A, arb_mat as AM, arb_series as S,ctx
import json,time
from pathlib import Path
import check_remainder as c
import certify as f
assert __debug__
ctx.prec=220
n=320
def diagonal_pair(v,w):
    # Simultaneous one-mode symplectic diagonalization via generalized
    # eigenvalues, then positive common balancing squeeze.
    nu=c.det(v).sqrt()
    m=c.tr(c.mm(c.inv(v),w))/2
    rad=(m*m-c.det(w)/c.det(v)).sqrt()
    a,b=nu*(m-rad),nu*(m+rad)
    assert a>0 and b>0
    k=A(float(np.sqrt(max(float(b.mid()),float(nu.mid()))/max(float(a.mid()),float(nu.mid())))))
    return (nu*k,nu/k),(a*k,b/k)
def density(d,N):
    x,y=d;den=(x+1)*(y+1)
    aa=(x-y)/den;bb=(x*y-1)/den
    h=[A(j).sqrt() for j in range(N)]
    M=[[A(0) for _ in range(N)] for _ in range(N)]
    M[0][0]=2/den.sqrt()
    for j in range(2,N,2):M[0][j]=aa*h[j-1]*M[0][j-2]/h[j]
    for i in range(1,N):
        for j in range(i%2,N,2):
            z=A(0)
            if j>0:z+=bb*h[j]*M[i-1][j-1]
            if i>=2:z+=aa*h[i-1]*M[i-2][j]
            M[i][j]=z/h[i]
    return M
def tail(d,N):
    v=np.array([float(x.mid()) for x in d])
    top=np.log1p(2/(max(v)-1))
    def fun(t):
        return -N*t-.5*sum(np.log1p(-.5*(v-1)*np.expm1(t)))
    t=A(float(minimize_scalar(fun,bounds=(0,top*.9999),method='bounded').x))
    terms=[1-(x-1)*(t.exp()-1)/2 for x in d]
    assert all(x>0 for x in terms)
    return ((-N*t).exp()/(terms[0]*terms[1]).sqrt()).upper()
def nuclear_upper(D):
    N=len(D)
    F=np.array([[float(x.mid()) for x in row] for row in D])
    vals,vecs=eigh((F+F.T)/2,check_finite=True)
    # Exact dyadic float entries are enclosed by Arb. For every Q and L,
    # ||Q L Q^T||_1 <= sum |L_j| ||Q_colj||_2^2.
    Q=AM([[A(float(x)) for x in row] for row in vecs])
    QL=AM([[A(float(vecs[i,j]))*A(float(vals[j])) for j in range(N)] for i in range(N)])
    approx=QL*Q.transpose()
    residual=AM(D)-approx
    frob=(sum(residual[i,j]*residual[i,j] for i in range(N) for j in range(N)).abs_upper()).sqrt()
    # Use abs_upper^2 for squares avoids dependency when crossing zero;
    # abs_upper of sum of interval products still encloses true sum.
    nu=sum(abs(A(float(vals[j])))*sum(Q[i,j]*Q[i,j] for i in range(N)) for j in range(N))
    return (nu+A(N).sqrt()*frob).upper(),frob.upper()
def corner(panel,q,p,t):
    ds=[c.series(x[0]) for x in panel.data(q)]
    V,W=c.cov(ds,c.series(A(p)),c.series(A(t)))
    d=diagonal_pair(c.coeff(V,0),c.coeff(W,0))
    mats=[density(x,n) for x in d]
    ta,tb=[tail(x,n) for x in d]
    ups=[];rs=[]
    for parity in [0,1]:
        D=[[mats[0][i][j]-mats[1][i][j] for j in range(parity,n,2)] for i in range(parity,n,2)]
        u,r=nuclear_upper(D);ups.append(u);rs.append(r)
    lower=(A('0.5')-sum(ups)/4-(ta.sqrt()+tb.sqrt())/2).lower()
    return dict(p=p,theta=t,P_H_lower=lower.str(18),tails=[x.str(12) for x in (ta,tb)],frob=[x.str(12) for x in rs]),lower
def main():
    before=time.monotonic()
    path=Path(__file__).parent
    rem=json.loads((path/'remainder_results.json').read_text())
    nodes,mass,_=f.source(A(1))
    panels=f.build(nodes,mass)
    results=[]
    for x in rem:
        q,p,t=x['limits'];q=A(q[0]).union(A(q[1]))
        panel=next(r for r in panels if abs(q-r.c)<r.d)
        rows=[];lbs=[]
        for pp in p:
            for tt in t:
                row,lb=corner(panel,q,pp,tt);rows.append(row);lbs.append(lb)
                print(row,flush=True)
        # q is already enclosed at all four corners, using total including
        # tiny q remainder is conservative.
        lower=(min(lbs)-A(x['total_error_upper']).upper()).lower()
        print('Cell lower bound:',lower,'> 0.22508:',lower>A('0.22508'),flush=True)
        results.append(dict(limits=x['limits'],corners=rows,cell_lower=lower.str(16),
                            exceeds_target=bool(lower>A('0.22508'))))
    (path/'corner_results.json').write_text(json.dumps(results,indent=2)+'\n')
    print('Completed two cells only, seconds',round(time.monotonic()-before,3),flush=True)
if __name__=='__main__':main()
