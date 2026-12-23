"""Bounded scalar FvdG screen; writes complete cell journal and final pending list.
Only cells explicitly excluded by interval fidelity are certified.
"""
import argparse,json,time,os
from pathlib import Path
from collections import Counter
from functools import lru_cache
import certify as f
from scalar_fidelity import *
from q_screen import D,cut,mu_bound
Ftarget=1-D
def encode(box):
    return [[str(a),str(b)] for a,b in box]
def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--seconds',type=int,default=45)
    parser.add_argument('--max-cells',type=int,default=200000)
    parser.add_argument('--strip',choices=['IR','UV'],required=True)
    arg=parser.parse_args()
    base=Path(__file__).parent
    t=time.monotonic()
    nodes,mass,_=f.source(A(1));panels=f.build(nodes,mass)
    lo,hi=(Q(1,4096),Q(1,256)) if arg.strip=='IR' else (Q(5,4),Q(13,4))
    ranges=[]
    for j in range(-34,4):
        a=Q(2)**j
        ranges.extend([(a,a*Q(3,2)),(a*Q(3,2),2*a)])
    roots=[]
    for k,(a,b) in enumerate(ranges):
        assert arb(a)==panels[k].c-panels[k].d and arb(b)==panels[k].c+panels[k].d
        l,r=max(a,lo),min(b,hi)
        if l<r:roots.append((k,((l,r),(Q(0),Q(1)),(Q(0),Q(1))),0))
    assert roots[0][1][0][0]==lo and roots[-1][1][0][1]==hi and all(a[1][0][1]==b[1][0][0] for a,b in zip(roots,roots[1:]))
    # Process from exterior toward putative minimum.
    if arg.strip=='UV':roots.reverse()
    @lru_cache(maxsize=16384)
    def data(k,l,r):
        return spectral(panels[k],l,r)
    @lru_cache(maxsize=16384)
    def relative_ok(k,l,r):
        return bool(mu_bound(panels[k],arb(l),arb(r))<cut)
    log=base/(arg.strip+'_journal.jsonl')
    outfile=base/(arg.strip+'_summary.json')
    assert not log.exists()
    done=[];counts=Counter();stack=[];lower_min=None
    def output(root_no):
        return dict(strip=arg.strip,counts=dict(counts),seconds=time.monotonic()-t,complete_roots=done,remaining_roots=[encode(x[1]) for x in roots[root_no+1:]],pending=[dict(panel=k,box=encode(b),depth=d) for k,b,d in stack],min_fidelity=None if lower_min is None else lower_min.str(35))
    with log.open('x',buffering=1) as stream:
        for i,rt in enumerate(roots):
            stack=[rt]
            while stack and time.monotonic()-t<arg.seconds and counts['visits']<arg.max_cells:
                k,b,depth=stack.pop()
                counts['visits']+=1
                F=None;pass_relative=relative_ok(k,*b[0])
                if not pass_relative:
                    try:F=fidelity_bound(data(k,*b[0]),*b[1],*b[2])
                    except (AssertionError,ValueError,ZeroDivisionError):pass
                if pass_relative or F is not None and F>Ftarget:
                    counts['certified']+=1
                    if not pass_relative:
                        lower_min=F if lower_min is None else min(lower_min,F)
                    row=dict(status='certified',panel=k,box=encode(b),relative=pass_relative,lower=None if F is None else F.str(40))
                else:
                    # Split heuristically in relative q, p, or phase width.
                    qlo,qhi=b[0];p0,p1=b[1];t0,t1=b[2]
                    qw=float((qhi-qlo)/qlo);pw=float(p1-p0)
                    # Coefficient sqrt(p(1-p)) varies more near endpoints.
                    pweight=max(pw,0.25*math.sqrt(pw) if p0==0 or p1==1 else 0)
                    tw=float(t1-t0)*2
                    axis=max(range(3),key=lambda j:[qw,pweight,tw][j])
                    a,c=b[axis];m=(a+c)/2;left=list(b);right=list(b);left[axis]=(a,m);right[axis]=(m,c)
                    stack.extend([(k,tuple(right),depth+1),(k,tuple(left),depth+1)])
                    counts['split']+=1
                    row=dict(status='split',panel=k,box=encode(b),axis=axis)
                stream.write(json.dumps(row,separators=(',',':'))+'\n')
                if counts['visits']%1024==0:
                    stream.flush();os.fsync(stream.fileno())
                if counts['visits']%10000==0:print(arg.strip,'progress',dict(counts),'queue',len(stack),'seconds',round(time.monotonic()-t,2),flush=True)
            if stack:
                print('TIME/CELL BUDGET, incomplete root',encode(rt[1]),flush=True)
                break
            done.append(encode(rt[1]));print('COMPLETED',encode(rt[1]),'counts',dict(counts),flush=True)
        stream.flush();os.fsync(stream.fileno())
    result=output(i)
    assert counts['visits']==counts['split']+counts['certified']
    outfile.write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps({k:v for k,v in result.items() if k not in ('pending','remaining_roots')}),flush=True)
if __name__=='__main__':main()
