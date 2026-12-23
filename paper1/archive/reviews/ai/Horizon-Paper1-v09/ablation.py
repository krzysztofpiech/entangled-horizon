from sensitivity import recompute,errors
import csv, numpy as np
from math import pi
from scipy.optimize import minimize
preps={'SRC':38.7005,'L1':4.7890625}
rows=list(csv.DictReader(open('sensitivity.csv')))
def evaluate(group,p,k,obj,b,r,t):
    a=preps[p]
    u,S,E=recompute(a,b,r,t,.5,details=True)
    ph,pe=errors(S,E)
    assert min(np.linalg.det(E),np.linalg.det(S))>=1-1.e-9
    writer.writerow([group,p,k,obj,a,b,.5/b,r,t,u,ph,pe,*S[np.triu_indices(2)],*E[np.triu_indices(2)]])
    return ph,pe
with open('candidates.csv','w') as dest:
    writer=csv.writer(dest)
    writer.writerow('group prep variant objective ap ad q0 r theta nU hom het S11 S12 S22 E11 E12 E22'.split())
    for row in rows:
        j=int(row['objective']=='heterodyne')
        keys=['refined_scale','refined_r','refined_theta']
        b,r,t=[float(row[x]) for x in keys]
        val=evaluate('table1',row['prep'],row['case'],row['objective'],b,r,t)
        assert abs(val[j]-float(row['refined_error']))<1e-10
    for p,a in preps.items():
        D=next(row for row in rows if row['prep']==p and row['case']=='D' and row['objective']=='homodyne')
        for b in [a,float(D['refined_scale'])]:
            for r in [1.,float(D['refined_r'])]:
                for t in [0.,pi,float(D['refined_theta'])]:
                    evaluate('fixed',p,'substitution','homodyne',b,r,t)
        for t in [0.,pi]:
            for label,idx in [('fixed',[]),('weight',[1]),('threshold',[0]),('both',[0,1])]:
                def vec(z):
                    v=np.array([a,1.])
                    v[idx]=np.exp(z)
                    return v
                def obj(z):
                    b,r=vec(z)
                    if b<.5 or b>200 or r<1/64 or r>64:return 1.
                    S,E=recompute(a,b,r,t,.5)
                    lo,hi=np.linalg.eigvals(np.linalg.solve(S,E)).real
                    return -max(hi,lo,1/lo,1/hi)
                choices=[np.geomspace(.5,200,65) if 0 in idx else [a],np.geomspace(1/64,64,33) if 1 in idx else [1]]
                if idx:
                    starts=[np.log([b,r])[idx] for b in choices[0] for r in choices[1]]
                    top=sorted(starts,key=obj)[:3]
                    fits=[minimize(obj,z,method='Nelder-Mead',options={'xatol':1.e-8,'fatol':1.e-10,'maxiter':600}) for z in top]
                    best=min(fits,key=lambda fit:fit.fun)
                    assert best.success
                    b,r=vec(best.x)
                else:b,r=a,1.
                evaluate('restricted',p,label,'homodyne',b,r,t)
