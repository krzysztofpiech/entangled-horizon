"""Cross-check selected R2 rectangles using repository F8f, without R2 Fock/jet arithmetic."""
import os
for k in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[k]='1'
import json,csv,sys
from fractions import Fraction as F
import check_corners as cc
import check_remainder as c
import certify as f
from flint import arb as A,ctx
import scipy,numpy
assert __debug__
ctx.prec=220
cc.n=352
def exact(s):
    v=F(s)
    return A(v.numerator)/v.denominator
def two(s):
    # The C++ streams use 17 significant digits.
    x=float(s)
    assert A(x).is_exact()
    return A(x)
def rows(path):
    with open(path) as r:
        return list(csv.DictReader(r,delimiter=' '))
data=json.load(open('qh_slab_inputs.json'))
q=exact(data['q_lo']).union(exact(data['q_hi']))
print('Arb bits',ctx.prec,'N',cc.n,'scipy',scipy.__version__,'numpy',numpy.__version__,'q',q.str(25))
nodes,mass,_=f.source(A(1))
panel=next(x for x in f.build(nodes,mass) if abs(q-x.c)<x.d)
ds=[c.series(x[0]) for x in panel.data(q)]
def verify(tag,row):
    p0,p1,t0,t1=[two(row[k]) for k in ('p_lo','p_hi','t_lo','t_hi')]
    print(tag,'bounds',*(float(x).hex() for x in [p0,p1,t0,t1]),flush=True)
    mid=c.cov(ds,c.series((p0+p1)/2),c.series((t0+t1)/2))
    seeds=[c.seed(c.coeff(v,0)) for v in mid]
    total=A(0)
    for k,width in enumerate((p1-p0,t1-t0)):
        v=c.cov(ds,c.series(p0.union(p1),k==0),c.series(t0.union(t1),k==1))
        m,b=zip(*(c.check(a,s) for a,s in zip(v,seeds)))
        cost=(sum(m)*width**2/32).upper()
        print('axis',k,'M_S M_E detB_S detB_E cost',*(x.str(12) for x in (*m,*b,cost)))
        total+=cost
    corners=[]
    for p in (p0,p1):
        for t in (t0,t1):
            values,lb=cc.corner(panel,q,p,t)
            print('corner',values['P_H_lower'],'tails',*values['tails'],'residuals',*values['frob'])
            corners.append(lb)
    lower=(min(corners)-total.upper()).lower()
    print('RESULT',tag,'F8f',lower.str(18),'reported',row['lb'],'above_R2',lower>two(row['lb']),'above_target',lower>exact('0.22508'),flush=True)
    assert lower>exact('0.22508') and lower>two(row['lb'])
for row in rows(sys.argv[1]):
    if row['tag'] in ('s2_722000','s3_37000','pilot','early0','s3_61800','s3_50400','s2_236000'):
        verify(row['tag'],row)
if len(sys.argv)>2:
    trials=rows(sys.argv[2])
    for m in '123':
        row=min((r for r in trials if r['method']==m and r['pass']=='1'),key=lambda r:float(r['margin']))
        verify('synthetic_'+row['tag']+'_'+row['trial'],row)
if len(sys.argv)>3:
    tiny=[s.split() for s in open(sys.argv[3]) if s.startswith('pilot at ')]
    assert len(tiny)==5
    for i in [0,3]:
        w=float(tiny[i][5])
        p,t=.96065213,2.22283387
        assert 'ok=1' in tiny[i]
        row=dict(p_lo=p-w,p_hi=p+w,t_lo=t-w,t_hi=t+w,lb=tiny[i][7].split('=')[1])
        verify('micro_'+str(i),row)
