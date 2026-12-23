import os,csv,sys
os.environ['HORIZON_ORDER']='280'
from sensitivity import recompute,errors
def rows(n):return list(csv.DictReader(open(n+'.csv')))
ap={'SRC':38.7005,'L1':4.7890625}
diff=[]
for c in rows('stressM' if '--both' in sys.argv else 'stress'):
 for sm,field in [(False,'hom'),(True,'smooth_hom')]:
    a=ap[c['prep']]
    S,E=recompute(a,*[float(c[k]) for k in ['ad','r','theta']],.5,sm,s=int(c['s']))
    diff.append(abs(errors(S,E)[0]-float(c[field])))
if '--both' not in sys.argv:
 for c in rows('candidates')+rows('prep'):
    S,E=recompute(*[float(c[k]) for k in ['ap','ad','r','theta']],.5)
    for k,y in zip(['hom','het'],errors(S,E)):
        if k in c:diff.append(abs(y-float(c[k])))
print(len(diff),max(diff))
assert max(diff)<1.e-9
