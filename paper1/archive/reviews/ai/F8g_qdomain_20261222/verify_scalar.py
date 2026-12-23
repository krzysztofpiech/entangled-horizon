"""Independent comparison of scalar formula with matrix-based F8f implementation."""
import certify as f
import check_remainder as c
from scalar_fidelity import *
import random
rng=random.Random(38403)
nodes,mass,_=f.source(A(1));panels=f.build(nodes,mass)
for k in range(40):
    q=A(str(10**rng.uniform(-4,1)));p=A(str(rng.random()));t=A(str(rng.uniform(0,2*math.pi)))
    panel=next(v for v in panels if abs(q-v.c)<v.d)
    spec=[x[0] for x in panel.data(q)][:6]
    v,w=c.cov([c.series(z) for z in spec],c.series(p),c.series(t))
    S,E=covariance(spec,p,(p*(1-p)).sqrt(),t)
    for m,scalar in [(v,S),(w,E)]:
        a,z,x=scalar
        raw=c.coeff(m,0);new=[[a+z,x],[x,a-z]]
        assert all(raw[i][j].overlaps(new[i][j]) for i in range(2) for j in range(2))
print('PASS: 40 random scalar/matrix covariance pairs overlap (point checks only).')
