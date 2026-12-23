"""Small targeted hardening checks. No full-domain scan."""
import copy,json,os,subprocess,sys,tempfile
from pathlib import Path
from types import SimpleNamespace
from flint import arb as A
import adaptive_f8f_v2 as f
import verify_checkpoint_v2 as v
def expect_reject(func,label):
    try:func()
    except (AssertionError,RuntimeError,ValueError) as err:
        print('PASS reject:',label, str(err),flush=True);return
    raise AssertionError('accepted invalid case: '+label)
def main():
    before=f.load_state(Path('adaptive_state_v2.json'))
    original=json.loads(Path(os.environ['F8F_V1_STATE']).read_text())
    assert before['corners']==original['corners']
    for path,node in before['nodes'].items():
        assert {k:w for k,w in node.items() if k!='path'}==original['nodes'][path]
    print('PASS numerical state matches audited v1, excluding new metadata/path fields',flush=True)
    with tempfile.TemporaryDirectory() as d:
        d=Path(d)
        bad=d/'bad.json'
        obj=copy.deepcopy(before);obj['metadata']['source_hashes']['certify.py']='0'*64
        f.save(bad,obj) # valid state digest, incorrect source fingerprint
        expect_reject(lambda:f.load_state(bad),'resealed wrong source fingerprint')
        obj=copy.deepcopy(before);obj['metadata']['environment']['python']='0.0'
        f.save(bad,obj)
        expect_reject(lambda:f.load_state(bad),'resealed wrong environment')
        f.save(bad,copy.deepcopy(before));obj=json.loads(bad.read_text());obj['nodes']['r']['status']='certified';bad.write_text(json.dumps(obj))
        expect_reject(lambda:f.load_state(bad),'unsealed modified state')
        # A maliciously resealed state with internally consistent higher
        # corner and leaf bounds can pass structure; fresh replay must fail.
        obj=copy.deepcopy(before)
        for item in obj['corners'].values():
            item['lower']=(A(item['lower']).lower()+A('0.001')).lower().str(60)
        for node in obj['nodes'].values():
            if node['status']=='certified':node['lower']=f.recombine(obj,node).str(50)
        f.save(bad,obj)
        v.verify(bad,True)
        expect_reject(lambda:v.verify(bad,False),'resealed inflated corner bounds under full replay')
        # An evaluation failure must subdivide, not accept and not crash.
        fail=d/'failure.json'
        old=f.cc.corner
        def injected(*args,**kwargs):raise ValueError('injected corner evaluation failure')
        f.cc.corner=injected
        try:s=f.run(SimpleNamespace(state=str(fail),steps=1,seconds=60))
        finally:f.cc.corner=old
        assert s['nodes']['r']['status']=='split' and not s['corners']
        assert 'injected' in s['nodes']['r']['failure']
        assert all(n['status']!='certified' for n in s['nodes'].values())
        print('PASS corner failure leads to split with no false certificate',flush=True)
        assert f.load_state(fail)
        lock=d/'locktest.json'
        with f.lock_state(lock):
            r=subprocess.run([sys.executable,str(Path(f.__file__).resolve()),'--state',str(lock),'--steps','0'],capture_output=True,text=True)
            assert r.returncode!=0 and 'state already held by another writer' in r.stderr
            assert not lock.exists()
        print('PASS concurrent writer denied',flush=True)
        r=subprocess.run([sys.executable,'-O',str(Path(f.__file__).resolve()),'--steps','0'],capture_output=True,text=True)
        assert r.returncode!=0 and '-O' in r.stderr
        print('PASS optimized Python mode rejected',flush=True)
    print('ALL TARGETED HARDENING TESTS PASSED',flush=True)
if __name__=='__main__':main()
