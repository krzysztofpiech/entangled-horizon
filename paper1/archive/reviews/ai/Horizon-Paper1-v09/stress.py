import csv,sys,numpy as np
from sensitivity import recompute,errors
with open('stress'+('M' if '--both' in sys.argv else '')+'.csv','w') as f:
 out=csv.writer(f)
 out.writerow('prep variant objective ad r theta s hom het smooth_hom nU S11 S12 S22 E11 E12 E22'.split())
 for p in list(csv.DictReader(open('candidates.csv')))[:16:2]:
    a,b,r,t=map(float,[p[k] for k in ['ap','ad','r','theta']])
    for s in (1,2,3):
        U,S,E=recompute(a,b,r,t,.5,False,True,s)
        assert np.linalg.det(E)>=1-1.e-9
        out.writerow([p['prep'],p['variant'],'homodyne',b,r,t,s,*errors(S,E),errors(*recompute(a,b,r,t,.5,True,False,s))[0],U,*S[np.triu_indices(2)],*E[np.triu_indices(2)]])
