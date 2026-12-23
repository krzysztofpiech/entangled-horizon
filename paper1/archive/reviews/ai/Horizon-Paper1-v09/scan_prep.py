import numpy as np,csv
from sensitivity import recompute,errors
from scipy.optimize import minimize
with open('prep.csv','w') as f:
 out=csv.writer(f)
 out.writerow('ap case ad q0 r theta hom nU'.split())
 for a in sorted([*np.geomspace(1,100,13),4.7890625,38.7005]):
    best={}
    for k in 'ABCD':
        ix={'A':[],'B':[1,2],'C':[0],'D':[0,1,2]}[k]
        def params(z):
            p=np.array([np.log(a),0.,0.]);p[ix]=z
            return np.exp(p[0]),np.exp(p[1]),p[2]%(2*np.pi)
        def obj(z):
            b,r,t=params(z)
            if not (.5-1e-10<=b<=200+1e-10 and 1/64<=r<=64):return 1
            S,E=recompute(a,b,r,t,.5)
            x,y=np.linalg.eigvals(np.linalg.solve(S,E)).real
            return -max(x,y,1/x,1/y)
        starts=[np.array([np.log(b),np.log(r),t])[ix] for b in ([a,*np.geomspace(.5,200,13)] if 0 in ix else [a]) for r in ([.5,1,2,4,8] if ix and 1 in ix else [1]) for t in (np.arange(8)*np.pi/4 if 2 in ix else [0])]
        if k=='D':starts.extend([np.array([np.log(b),np.log(r),t]) for b,r,t in best.values()])
        z0=sorted(starts,key=obj)[:3]
        if ix:
            for z in z0.copy():
                sol=minimize(obj,z,method='Nelder-Mead',options={'xatol':2e-6,'fatol':1e-8,'maxiter':600})
                if sol.success:z0.append(sol.x)
        b,r,t=best[k]=params(min(z0,key=obj))
        u,S,E=recompute(a,b,r,t,.5,details=True)
        assert np.linalg.det(E)>=1-1e-8
        out.writerow([a,k,b,.5/b,r,t,errors(S,E)[0],u])
        f.flush()
