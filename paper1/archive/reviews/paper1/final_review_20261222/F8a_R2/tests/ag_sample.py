"""Small targeted replay of additional archived rectangles. Only the four root groups have paths."""
from collections import defaultdict
import csv, subprocess, sys
from pathlib import Path
sys.path.insert(0,str(Path.cwd()))
import verify_topology as vt
assert __debug__
def rows(name):
    with open(name) as f:return list(csv.DictReader(f,delimiter='\t'))
def rect(r):
    return [r[k] for k in ('p_lo','p_hi','theta_lo','theta_hi')]
def lb(r):return vt.number(r['lb'])
sample=rows('sample_complete_roots_r1.tsv')
core=rows('hardest_core_leaves_r1.tsv')
assert len(sample)==3297 and len(core)==12
roots=defaultdict(list)
for r in sample:roots[vt.uint(r['root'])].append(r)
assert set(roots)=={0,500,1878,2006}
for k,group in roots.items():
    levels=[{} for _ in range(vt.MAX_DEPTH+1)]
    for r in group:
        path,depth=vt.uint(r['path']),vt.uint(r['depth'])
        assert path.bit_length()==depth+1 and path not in levels[depth]
        assert vt.TARGET<lb(r)<=.5 and vt.uint(r['cutoff']) in vt.CUTOFFS[vt.uint(r['method'])]
        b=tuple(map(vt.exact,rect(r)))
        assert b[0]<b[1] and b[2]<b[3]
        levels[depth][path]=b
    vt.cover_root(k,levels)
    print('archived R1 root coverage only',k,len(group))
chosen=[]
for method in ('1','2'):
    chosen.extend(sorted([r for r in sample if r['method']==method],key=lb)[:5])
chosen.extend(sorted(core,key=lb))
assert len(chosen)==22
with open('selected.txt','w') as f:
    print('header',file=f)
    for i,r in enumerate(chosen):
        print('ag'+str(i),r['method'],i,1,*(vt.number(s) for s in rect(r)),file=f)
with open('selected.txt') as f,open('out.txt','w') as g:
    subprocess.run(['./stress'],stdin=f,stdout=g,timeout=100,check=True)
with open('out.txt') as f:actual=list(csv.DictReader(f,delimiter=' '))
for r,a in zip(chosen,actual,strict=True):
    assert [vt.number(s) for s in rect(r)]==[float(a[k]) for k in ('p_lo','p_hi','t_lo','t_hi')]
    assert a['pass']=='1' and a['method']==r['method'] and a['N']==r['cutoff']
    print('method',a['method'],'root/path',r.get('root','-'),r.get('path','-'),'core_rank',r.get('rank','-'),
          'R1',lb(r),'R2',a['lb'],'margin',a['margin'],'delta',float(a['lb'])-lb(r))
print('R2 22/22 accepted, 5 S1 + 5 S2 + 12 core S3. No coverage claim for the core.')
