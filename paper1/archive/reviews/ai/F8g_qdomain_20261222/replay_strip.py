"""Pack exact DFS partition topology; replay ALL visited certificates using Arb.
Opcodes 0/1/2 split q/p/phase, 3 scalar fidelity PASS, 4 relative PASS.
Partial root is retained, no full-domain claim for pending nodes.
"""
import argparse,json,hashlib,time,gzip
from pathlib import Path
from collections import Counter
from functools import lru_cache
from scalar_fidelity import *
from q_screen import D,cut,mu_bound
Ftarget=1-D
def encode(b):return [[str(a),str(c)] for a,c in b]
def root_list(strip):
    low,high=(Q(1,4096),Q(1,256)) if strip=='IR' else (Q(5,4),Q(13,4))
    ranges=[]
    for j in range(-34,4):
        a=Q(2)**j;ranges.extend([(a,a*Q(3,2)),(a*Q(3,2),2*a)])
    roots=[]
    for k,(a,c) in enumerate(ranges):
        l,r=max(a,low),min(c,high)
        if l<r:roots.append((k,((l,r),(Q(0),Q(1)),(Q(0),Q(1)))))
    return roots[::-1] if strip=='UV' else roots
def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('strip',choices=['IR','UV'])
    parser.add_argument('--pack',action='store_true')
    arg=parser.parse_args();base=Path(__file__).parent
    t=time.monotonic();roots=root_list(arg.strip)
    nodes,mass,_=f.source(A(1));panels=f.build(nodes,mass)
    top=base/(arg.strip+'_topology.gz')
    if arg.pack:
        raw=(base/(arg.strip+'_journal.jsonl')).read_bytes()
        rows=[json.loads(line) for line in raw.splitlines()]
        ops=bytes(r['axis'] if r['status']=='split' else 4 if r['relative'] else 3 for r in rows)
    else:
        raw=None;rows=None;ops=gzip.decompress(top.read_bytes())
    summary=json.loads((base/(arg.strip+'_summary.json')).read_text())
    assert len(ops)==summary['counts']['visits']
    @lru_cache(maxsize=16384)
    def data(k,l,r):return spectral(panels[k],l,r)
    @lru_cache(maxsize=16384)
    def mb(k,l,r):return mu_bound(panels[k],arb(l),arb(r))
    counts=Counter();done=[];stack=[];i=0;worst=None;curmin=None;perroot=[]
    for off,op in enumerate(ops):
        if not stack:
            k,b=roots[i];stack=[(k,b,0)]
            curmin=None
        k,b,depth=stack.pop()
        if rows is not None:
            row=rows[off]
            assert row['panel']==k and row['box']==encode(b)
        if op in [0,1,2]:
            l,r=b[op];m=(l+r)/2
            left=list(b);right=list(b);left[op]=(l,m);right[op]=(m,r)
            assert l<m<r
            stack.extend([(k,tuple(right),depth+1),(k,tuple(left),depth+1)]);counts['split']+=1
        else:
            assert op in [3,4]
            if op==3:
                F=fidelity_bound(data(k,*b[0]),*b[1],*b[2]);assert F is not None and F>Ftarget
                bound=((1-(1-F).sqrt())/2).lower()
            else:
                m=mb(k,*b[0]);assert m<cut
                bound=((1-(m/(2-m)).sqrt())/2).lower()
            assert bound>A('0.22508')
            worst=bound if worst is None else min(worst,bound)
            curmin=bound if curmin is None else min(curmin,bound)
            counts['certified']+=1
            if op==3:counts['fidelity']+=1
            else:counts['relative']+=1
        if not stack:
            done.append(encode(roots[i][1]));perroot.append(curmin.str(35));i+=1
    assert summary['complete_roots']==done
    assert summary['pending']==[dict(panel=k,box=encode(b),depth=d) for k,b,d in stack]
    remaining=roots[i+1:] if stack else roots[i:]
    assert summary['remaining_roots']==[encode(rt[1]) for rt in remaining]
    assert all(counts[k]==summary['counts'][k] for k in ['split','certified'])
    if arg.pack:
        top.write_bytes(gzip.compress(ops,mtime=0))
        assert gzip.decompress(top.read_bytes())==ops
    result=dict(strip=arg.strip,verified_opcodes=len(ops),counts=dict(counts),complete_roots=done,complete_roots_lower=perroot,pending_cells=len(stack),unstarted_roots=len(remaining),min_visited_lower=worst.str(35),topology_sha256=hashlib.sha256(top.read_bytes()).hexdigest(),raw_journal_sha256=hashlib.sha256(raw).hexdigest() if raw else None,seconds=time.monotonic()-t)
    print(json.dumps(result,indent=2),flush=True)
    (base/(arg.strip+'_replay_result.json')).write_text(json.dumps(result,indent=2)+'\n')
if __name__=='__main__':main()
