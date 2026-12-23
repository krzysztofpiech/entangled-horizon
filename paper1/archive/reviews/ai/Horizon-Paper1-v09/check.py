import csv,pathlib
def read(name):return list(csv.DictReader(open(name+'.csv')))
rows=read('candidates')
src=pathlib.Path('Horizon-Paper1-v09.tex').read_text().replace(' ','')
def check(v):
    line='&'.join('%.6f'%float(x) for x in v)
    assert line in src,line
assert len(rows)==56
for a,b in zip(rows[:16:2],rows[1:16:2]):
    assert a['prep']==b['prep'] and a['variant']==b['variant']
    check([a['r'],a['theta'],b['r'],b['theta']])
    assert ('%.6f&%.4f&%.6f'%(float(a['hom']),float(b['ad']),float(b['het']))) in src
for j in (28,32,48,52):check([r['hom'] for r in rows[j:j+4]])
for r in read('bounds'):
    assert float(r['bound'])<1e-7
    if r['case']=='pi':
        check([r['renormalized']])
        continue
    a=next(x for x in rows[:16:2] if x['prep']==r['prep'] and x['variant']==r['case'])
    check([r['renormalized'],a['hom'],a['het']])
    if r['case']=='D':
        test=next(x for x in read('fock_check') if x['prep']==r['prep'] and x['N']=='3072')
        assert abs(float(test['raw_error'])-float(r['raw']))<3e-15
for a,b in zip(read('stress'),read('stressM')):
    if a['s']=='3' and a['variant'] in 'AD':
        check([x[k] for x in [a,b] for k in ['hom','smooth_hom']])
for p in ['SRC','L1']:
 for s in ['1','2']:
    vals=[]
    for k in 'AD':
        a=next(x for x in read('stress') if (x['prep'],x['variant'],x['s'])==(p,k,s))
        b=next(x for x in read('stress_bounds') if (x['prep'],x['case'],x['s'])==(p,k,s))
        assert float(b['bound'])<1e-7
        vals.extend([a['hom'],b['renormalized']])
    check(vals)
g=read('prep')
assert len(g)==60
for i in range(0,60,4):
 e=[float(r['hom']) for r in g[i:i+4]]
 assert e[-1]<=min(e[:3])
print('All tables and D basis comparisons passed, 15 scans checked.')
