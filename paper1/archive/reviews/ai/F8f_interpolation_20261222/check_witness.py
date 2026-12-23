"""Rigorous upper bound on P_H at a rational free-q witness.
Compression is trace-norm contractive; no infinite tail bound is needed
for this direction. Floating-point eigenvectors serve only as dual witnesses.
"""
import check_corners as c
from flint import arb as A, arb_mat as AM,ctx
import numpy as np
from scipy.linalg import eigh
from pathlib import Path
import json,time
assert __debug__
def nuclear_lower(D):
    N=len(D)
    F=np.array([[float(x.mid()) for x in row] for row in D])
    vals,vecs=eigh((F+F.T)/2,check_finite=True)
    Q=AM([[A(float(x)) for x in row] for row in vecs])
    Qs=AM([[A(float(vecs[i,j]))*int(np.sign(vals[j])) for j in range(N)] for i in range(N)])
    # ||Q sign(Lambda) Q^T||_op <= ||Q^T Q||_op
    G=Q.transpose()*Q
    e=(sum((G[i,j]-int(i==j)).abs_upper()**2 for i in range(N) for j in range(N))).sqrt().upper()
    W=Qs*Q.transpose()
    tr=sum(W[i,j]*D[j][i] for i in range(N) for j in range(N))
    out=(tr/(1+e)).lower()
    return out,e
def main():
    before=time.monotonic()
    q,p,t='0.09076152376839089','0.9612036241628117','2.2231869294090307'
    f=c.f
    nodes,mass,_=f.source(A(1))
    panels=f.build(nodes,mass)
    panel=next(r for r in panels if abs(A(q)-r.c)<r.d)
    ds=[c.c.series(x[0]) for x in panel.data(A(q))]
    V,W=c.c.cov(ds,c.c.series(A(p)),c.c.series(A(t)))
    d=c.diagonal_pair(c.c.coeff(V,0),c.c.coeff(W,0))
    mats=[c.density(x,c.n) for x in d]
    lbs=[];es=[]
    for parity in [0,1]:
        D=[[mats[0][i][j]-mats[1][i][j] for j in range(parity,c.n,2)] for i in range(parity,c.n,2)]
        v,e=nuclear_lower(D)
        lbs.append(v);es.append(e)
    upper=(A('0.5')-sum(lbs)/4).upper()
    result=dict(q=q,p=p,theta=t,N=c.n,P_H_upper=upper.str(20),nuclear_lowers=[x.str(20) for x in lbs],
                gram_errors=[x.str(20) for x in es],certified=bool(upper<A('0.225072')))
    assert result['certified']
    print(json.dumps(result,indent=2));print('PASS: certified witness only, seconds',round(time.monotonic()-before,3))
    Path(__file__).with_name('witness_result.json').write_text(json.dumps(result,indent=2)+'\n')
if __name__=='__main__':main()
