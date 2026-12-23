"""Hardened, fixed-q_h F8f prototype. Mathematical kernel unchanged.
Run only with the archived F7c and F8f directories on PYTHONPATH.
"""
if not __debug__:
    raise RuntimeError('Optimized Python (-O) is forbidden for certification')
import argparse, contextlib, fcntl, hashlib, json, os, platform, sys, time
from decimal import Decimal, getcontext
from pathlib import Path
import check_corners as cc
import check_remainder as cr
import certify as f
import numpy, scipy, flint
from flint import arb as A, ctx
getcontext().prec=100
ROOT=[['0.9604','0.9610'],['2.219','2.227']]
Q=['0.0862264249019950','0.0862264249019954']
TARGET='0.22508'
MAX_DEPTH=18
NUMERICAL_FAILURES=(AssertionError,ValueError,ArithmeticError,numpy.linalg.LinAlgError)
def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()
def metadata():
    paths=[Path(__file__),Path(cc.__file__),Path(cr.__file__),Path(f.__file__),Path(f.__file__).parent/'prep.csv']
    return dict(schema=2,root=ROOT,q=Q,target=TARGET,precision=ctx.prec,N=cc.n,max_depth=MAX_DEPTH,
                source_hashes={p.name:sha(p) for p in paths},
                environment=dict(python=platform.python_version(),numpy=numpy.__version__,scipy=scipy.__version__,
                                 python_flint=flint.__version__,flint_backend=str(getattr(flint,'__flint_version__','unreported')),
                                 machine=platform.machine()))
def digest(state):
    payload={k:v for k,v in state.items() if k!='state_sha256'}
    return hashlib.sha256(json.dumps(payload,sort_keys=True,separators=(',',':'),ensure_ascii=False,allow_nan=False).encode()).hexdigest()
def save(path,s):
    if 'metadata' in s:
        s['state_sha256']=digest(s)
    tmp=path.with_name(path.name+'.tmp')
    with tmp.open('w') as stream:
        json.dump(s,stream,indent=2,sort_keys=True,allow_nan=False)
        stream.write('\n');stream.flush();os.fsync(stream.fileno())
    os.replace(tmp,path)
    fd=os.open(str(path.parent),os.O_RDONLY)
    try:os.fsync(fd)
    finally:os.close(fd)
@contextlib.contextmanager
def lock_state(path):
    # Never unlink the persistent lock inode; the kernel releases flock on exit.
    with path.with_name(path.name+'.lock').open('a') as fd:
        try:fcntl.flock(fd,fcntl.LOCK_EX|fcntl.LOCK_NB)
        except BlockingIOError as e:raise RuntimeError('state already held by another writer') from e
        try:yield
        finally:fcntl.flock(fd,fcntl.LOCK_UN)
def split(box,axis):
    a,b=map(Decimal,box[axis]);mid=(a+b)/2
    assert a<mid<b
    left=[x.copy() for x in box];right=[x.copy() for x in box]
    left[axis][1]=right[axis][0]=format(mid,'f')
    return left,right
def keys_for(box):
    return [p+','+t for p in box[0] for t in box[1]]
def corner_lower(item):
    v=A(item['lower'])
    assert v.is_finite()
    return v.lower()
def recombine(s,node):
    keys=keys_for(node['box'])
    assert node['corners']==keys and node['remainder']['limits']==[Q]+node['box']
    rem=A(node['remainder']['total_error_upper']).upper()
    assert rem.is_finite() and rem>=0
    return (min(corner_lower(s['corners'][key]) for key in keys)-rem).lower()
def validate_tree(s):
    nodes=s['nodes'];seen=set()
    def visit(path,box):
        assert path in nodes and path not in seen;seen.add(path);node=nodes[path]
        assert node['box']==box
        if node['status']=='split':
            axis=node['axis'];assert axis in (0,1)
            lo,hi=split(box,axis);visit(path+'0',lo);visit(path+'1',hi)
        else:
            assert node['status'] in ['certified','pending','unresolved']
            if node['status']=='certified':
                lb=recombine(s,node);assert lb>A(TARGET)
                stored=A(node['lower']);assert stored>A(TARGET) and stored.lower()<=lb
    visit('r',ROOT);assert seen==set(nodes)
def load_state(state):
    s=json.loads(state.read_text())
    assert s.get('state_sha256')==digest(s),'state digest mismatch'
    assert s['metadata']==metadata(),'checkpoint/source/environment mismatch'
    validate_tree(s)
    return s
def panel_for_q():
    nodes,mass,_=f.source(A(1))
    q=A(Q[0]).union(A(Q[1]))
    panel=next(v for v in f.build(nodes,mass) if abs(q-v.c)<v.d)
    return panel,q
def evaluate_node(s,node,panel,q,state):
    box=node['box'];rem=None
    # Successful corners can be reused after a failed sibling evaluation.
    try:
        rem=cr.calc(panel,[Q]+box)
        assert A(rem['total_error_upper']).is_finite()
        rows=[]
        for p in box[0]:
            for t in box[1]:
                key=p+','+t
                if key not in s['corners']:
                    row,lb=cc.corner(panel,q,p,t)
                    assert lb.is_finite()
                    s['corners'][key]=dict(row=row,lower=lb.str(60))
                    save(state,s)
                rows.append(key)
        node.update(remainder=rem,corners=rows)
        lower=recombine(s,node)
        node['lower']=lower.str(50)
        if lower>A(TARGET):
            node['status']='certified'
    except NUMERICAL_FAILURES as err:
        node['failure']=f'{type(err).__name__}: {err}'
        # No numerical failure is interpreted as a certificate.
        assert node['status']=='pending'
    if node['status']!='certified':
        if len(node['path'])-1>=MAX_DEPTH:
            node['status']='unresolved'
        else:
            if rem is not None:
                # Only a split heuristic; not part of proof.
                try:
                    axis=max(range(2),key=lambda j:float(A(rem['components'][j+1]['remainder']).upper()))
                except NUMERICAL_FAILURES:axis=(len(node['path'])-1)%2
            else:axis=(len(node['path'])-1)%2
            lo,hi=split(box,axis)
            path=node['path']
            node.update(status='split',axis=axis)
            s['nodes'][path+'0']=dict(box=lo,status='pending',path=path+'0')
            s['nodes'][path+'1']=dict(box=hi,status='pending',path=path+'1')
    validate_tree(s)
    save(state,s)
def run(args):
    state=Path(args.state).resolve();state.parent.mkdir(parents=True,exist_ok=True)
    with lock_state(state):
        if state.exists():s=load_state(state)
        else:
            s=dict(metadata=metadata(),nodes={'r':dict(box=ROOT,status='pending',path='r')},corners={})
            save(state,s)
        before=time.monotonic();panel,q=panel_for_q();iterations=0
        while iterations<args.steps and time.monotonic()-before<args.seconds:
            paths=sorted(k for k,v in s['nodes'].items() if v['status']=='pending')
            if not paths:break
            path=paths[0];node=s['nodes'][path]
            assert node['path']==path
            evaluate_node(s,node,panel,q,state)
            iterations+=1
            print(path,node['status'],node.get('lower',node.get('failure','no bound')),flush=True)
        validate_tree(s)
        counts={k:sum(v['status']==k for v in s['nodes'].values()) for k in ['certified','split','pending','unresolved']}
        assert counts['certified']+counts['pending']+counts['unresolved']==counts['split']+1
        lower=min((recombine(s,v) for v in s['nodes'].values() if v['status']=='certified'),default=None)
        summary=dict(counts=counts,corners=len(s['corners']),completed=(counts['pending']==counts['unresolved']==0),
                     certified_min_lower=None if lower is None else lower.str(40),
                     wall_seconds=time.monotonic()-before,iterations=iterations,state_sha256=s['state_sha256'])
        print(json.dumps(summary,indent=2),flush=True)
        save(state.with_name(state.stem+'_summary.json'),summary)
        return s
def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--steps',type=int,default=80)
    parser.add_argument('--seconds',type=float,default=60)
    parser.add_argument('--state',default='adaptive_state_v2.json')
    args=parser.parse_args()
    assert args.steps>=0 and args.seconds>0
    run(args)
if __name__=='__main__':main()
