"""F8g: exclude whole q strips via relative Gaussian fidelity. Reuse F7c budgets.
No Fock matrices. The new analytic lemma is in F8g_proof.md.
"""
from flint import arb as A, ctx
from pathlib import Path
import certify as f
import json,time,collections
assert __debug__
target=A("0.22508")
D=(1-2*target)**2
cut=2*D/(1+D)
# All endpoints exactly dyadic.
ranges=[(f.qmin,A(1)/4096),(A(13)/4,A(16))]
def lb(m):
    return ((1-(m/(2-m)).sqrt())/2).lower()
def mu_bound(panel,l,r):
    dat=list(panel.data(l.union(r)))
    try:
        # Either independently valid bound can be used.
        e=f.envelope(dat).upper()
    except Exception:
        e=A(2)
    try:
        obj=f.obj(dat)
        if obj is not None and obj[0]>0:e=min(e,obj[0].upper())
    except (ValueError,ZeroDivisionError):
        pass
    return e
def main():
    before=time.monotonic()
    nodes,mass,_=f.source(A(1))
    panels=f.build(nodes,mass)
    leaves=[];count=collections.Counter()
    for lo,hi in ranges:
        intervals=[(p,max(lo,p.c-p.d),min(hi,p.c+p.d)) for p in panels if max(lo,p.c-p.d)<min(hi,p.c+p.d)]
        assert intervals[0][1]==lo and intervals[-1][2]==hi
        assert all(x[2]==y[1] for x,y in zip(intervals,intervals[1:]))
        stack=[(l,r,0,p) for p,l,r in intervals[::-1]]
        strip=[]
        while stack:
            l,r,d,p=stack.pop();count['evaluations']+=1
            assert d<=24 and count['evaluations']<=50000
            m=mu_bound(p,l,r)
            if m<cut:
                lower=lb(m);assert lower>target
                row=dict(qlo=l.str(80),qhi=r.str(80),mu_upper=m.str(40),P_H_lower=lower.str(40),depth=d)
                leaves.append(row);strip.append((l,r,lower));count['leaves']+=1
            else:
                mid=(l+r)/2
                stack.extend([(mid,r,d+1,p),(l,mid,d+1,p)]);count['splits']+=1
        assert strip[0][0]==lo and strip[-1][1]==hi and all(x[1]==y[0] for x,y in zip(strip,strip[1:]))
        print('CERTIFIED',lo.str(15),hi.str(15),'leaves',len(strip),'P_H >=',min(x[2] for x in strip).str(20),flush=True)
        Path(__file__).with_name('q_screen_leaves.json').write_text(json.dumps(leaves,indent=2)+'\n')
    print('target',target,'mu cutoff',cut,'counts',dict(count),'wall',time.monotonic()-before,flush=True)
if __name__=='__main__':main()
