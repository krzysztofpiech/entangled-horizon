"""Regression against the fixed R1 audit fixtures. Tables have a single-space delimiter."""
import sys,csv
from pathlib import Path
assert __debug__
L=Path(sys.argv[1])
fixtures=Path(__file__).parent/'fixtures'
def read(path):
    with open(path) as f:return list(csv.DictReader(f,delimiter=' '))
for name in ['paths.tsv','stress.tsv']:
    old,new=read(fixtures/name),read(L/name)
    stress=name=='stress.tsv'
    assert len(new)==(75 if stress else 21)
    identifiers=['tag','method','N','p_lo','p_hi','t_lo','t_hi']
    identifiers+=['trial','scale'] if stress else ['root','path','depth']
    for a,b in zip(old,new,strict=True):
        assert all(a[k]==b[k] for k in identifiers),(a,b)
        assert (float(a['margin'])>0)==(float(b['margin'])>0)
        if stress:assert a['pass']==b['pass']
        else:assert float(b['margin'])>0
    print(name,len(new),'same boxes, methods, cutoffs and decisions')
    for m in '123':
        rows=[r for r in new if r['method']==m]
        best=min((r for r in rows if float(r['margin'])>0),key=lambda r:float(r['margin']))
        delta=max(abs(float(a['lb'])-float(b['lb'])) for a,b in zip(old,new) if b['method']==m)
        print('stage',m,'n',len(rows),'positive',sum(float(r['margin'])>0 for r in rows),
              'tightest',best['tag'],best.get('trial','-'),'lb',best['lb'],'margin',best['margin'],'max_abs_change',delta)
        if m!='2': assert delta==0
        if stress: assert any(float(r['margin'])<0 for r in rows)
def lines(name):return (L/name).read_text().splitlines()
a,b=lines('baseline.log'),lines('probes.log')
for row in b[:8]:
    assert ('guard_accepted=1' in row)==row.startswith('RN '),row
assert 'BBP V=2I D=0I UB=0' in b
assert sum('NumericFailure' in s for s in a)==7
assert all('NumericFailure' not in s for s in b)
assert sum(s.startswith('pilot at ') and 'ok=1' in s for s in b)==5
print('R1 7 BBP exceptions, R2 zero. R2 7 bad FP configurations rejected. Microcases 5/5 completed.')
