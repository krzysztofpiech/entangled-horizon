"""Transactional and parser regressions. Real computations limited to roots 0,1,2,500,1800."""
import contextlib
import errno
import io
import os
from pathlib import Path
import shutil
import signal
import subprocess
import sys
import tempfile
from unittest.mock import patch

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import replay as cp
import verify_topology as vt
assert __debug__
worker=Path('worker').resolve()
bits=cp.HERE/'qh_slab_inputs_r2.bits'
base=Path('base')
command=[sys.executable,'-B',str(cp.HERE/'replay.py')]
n=0

def check(label):
    global n
    n+=1
    print('OK',n,label)

def call(action,state,*options,code=2,exe=worker,inp=bits):
    result=subprocess.run([*command,action,str(state),'--worker',str(exe),'--bits',str(inp),*options],
                          capture_output=True,text=True,timeout=8)
    assert result.returncode==code,(options,result)
    assert 'COMPLETE ' not in result.stdout and 'PASS' not in result.stdout
    return result.stdout+result.stderr

def expect_failure(label,fn,reason):
    try:fn()
    except (OSError,ValueError) as e:
        assert reason in str(e),(label,e)
        check(label)
    else:raise AssertionError(label)

for value in ('-1','2048','1x','00',''):
    p=subprocess.run([worker,'--root',value,bits,cp.TARGET],capture_output=True,timeout=5)
    assert p.returncode==2 and not p.stdout
check('worker rejects malformed and out-of-range indices')
for opts in ([],['--a'],['--limit','0'],['--limit','2048'],['--roots','0,0'],['--roots','2048'],
             ['--roots','-1'],['--roots','01'],['--roots','1','--limit','1']):
    call('start',base,*opts)
    assert not base.exists()
check('explicit scope required, ambiguous and invalid selectors rejected')
call('start',base,'--roots','0,500,1800',code=3)
check('bounded run exits 3, no global output')
call('start',base,'--limit','1')
assert len(list(base.glob('*.ckpt')))==3 and not (base/cp.FINAL).exists()
check('start never replaces a prior state')
run=cp.sha((base/cp.MANIFEST).read_bytes())
def copy():
    return shutil.copytree(base,Path(tempfile.mkdtemp())/'x')
def overwrite(path,raw):
    path.chmod(0o600)
    path.write_bytes(raw)

def reject(label,state,reason,**kwargs):
    r=call('resume',state,'--limit','1',**kwargs)
    assert reason in r and 'WORK root=' not in r and not (state/cp.filename(1)).exists(),r
    check(label)

bad=copy()
(bad/cp.MANIFEST).unlink()
reject('missing manifest',bad,'run.json')
bad=copy()
overwrite(bad/cp.MANIFEST,b'{"config":')
reject('interrupted manifest',bad,'STOPPED')
bad=copy()
agent=Path('copy-control')
agent.mkdir()
for name in ['replay.py','verify_topology.py','certify_qh_slab_r2.cpp']:
    shutil.copyfile(cp.HERE/name,agent/name)
with (agent/'verify_topology.py').open('a') as f:f.write('\n# different revision\n')
real=command[-1]
command[-1]=str(agent/'replay.py')
reject('different verifier',bad,'run identity mismatch')
command[-1]=real
other=Path('other')
call('start',other,'--limit','1',code=3)
f=cp.filename(0)
bad=copy()
overwrite(bad/f,(other/f).read_bytes())
reject('foreign run with same inputs',bad,'identity or SHA-256')
bad=copy()
overwrite(bad/f,(bad/cp.filename(500)).read_bytes())
reject('swapped checkpoint',bad,'identity or SHA-256')
for label,change in [('truncation',lambda b:b[:-1]),('bit edit',lambda b:b.replace(b'END_ROOT',b'END_ROOTX'))]:
    bad=copy()
    overwrite(bad/f,change((bad/f).read_bytes()))
    reject(label,bad,'identity or SHA-256')
bad=copy()
(bad/'root-2048.ckpt').write_bytes((bad/f).read_bytes())
reject('extra root outside grid',bad,'unexpected files')
bad=copy()
(bad/f).unlink()
(bad/f).symlink_to((base/f).resolve())
reject('symlink instead of a root',bad,'not a regular file')
bad=copy()
overwrite(bad/cp.MANIFEST,(bad/cp.MANIFEST).read_bytes().replace(b'0.22508',b'0.22509'))
reject('changed threshold in manifest',bad,'run identity mismatch')
bad=copy()
(bad/cp.FINAL).write_bytes(b'F8A_LEAVES_R2\tCOMPLETE\n')
reject('premature final trace',bad,'incomplete coverage')
changed=Path('changed.bits')
changed.write_bytes(bits.read_bytes()+b'\n')
reject('input byte change',copy(),'unexpected input digest',inp=changed)
binary=Path('changed-worker')
binary.write_bytes(worker.read_bytes()+b'changed')
binary.chmod(0o700)
reject('different executable',copy(),'run identity mismatch',exe=binary)
bad=copy()
(bad/f).unlink()
r=call('resume',bad,'--limit','1',code=3)
assert r.count('WORK root=')==1 and 'WORK root=0' in r and (bad/f).read_bytes()==(base/f).read_bytes()
check('missing checkpoint recomputed deterministically')
bad=copy()
r=call('resume',bad,'--limit','2','--jobs','2',code=3)
assert (bad/cp.filename(1)).exists() and (bad/cp.filename(2)).exists() and r.count('WORK root=')==2
check('limit counts only missing roots')

# Even a correctly checksummed malformed payload must fail independent structural checks.
def alter(label,root,edit,reason):
    bad=copy()
    _,stream=cp.load_root(bad,run,root)
    lines=stream.decode().splitlines()
    edit(lines)
    data=('\n'.join(lines)+'\n').encode()
    overwrite(bad/cp.filename(root),cp.envelope(run,root,data))
    reject(label,bad,reason)
def field(lines,i,j,value):
    a=lines[i].split('\t')
    a[j]=value
    lines[i]='\t'.join(a)
alter('wrong root header',0,lambda x:field(x,0,1,'1'),'wrong root header')
alter('wrong leaf root',0,lambda x:field(x,1,0,'1'),'wrong root')
alter('impossible cutoff',0,lambda x:field(x,1,9,'3'),'method/cutoff')
alter('lb at machine threshold',0,lambda x:field(x,1,8,vt.TARGET.hex()),'bound incompatible')
alter('duplicate leaf',0,lambda x:x.insert(1,x[1]),'duplicate leaf')
alter('missing sibling',1800,lambda x:x.pop(1),'missing sibling')
alter('wrong root boundary',0,lambda x:field(x,1,4,'0x1p-6'),'not fully covered')
alter('wrong stage counts',0,lambda x:field(x,-1,1,'2'),'counters/minimum')
alter('wrong root minimum',0,lambda x:field(x,-1,-1,'0x1p-2'),'counters/minimum')
alter('missing footer',0,lambda x:x.pop(),'truncated root')
alter('trailing data',0,lambda x:x.append('extra'),'root footer')

# Private copies only. Interrupt the writer exactly before and after the link.
for where in ('before','after'):
    state=copy()
    new=cp.filename(1)
    real_link=os.link
    _,payload=cp.load_root(bad,run,1)
    def crash(src,dst):
        if where=='after':real_link(src,dst)
        os.kill(os.getpid(),signal.SIGKILL)
    pid=os.fork()
    if pid==0:
        with cp.directory(state) as fd,patch('os.link',crash):
            cp.publish(state/new,fd,lambda f:f.write(cp.envelope(run,1,payload)))
        os._exit(5)
    assert os.waitpid(pid,0)[1]==signal.SIGKILL
    assert (state/new).exists()==(where=='after')
    result=call('resume',state,'--roots','1',code=3)
    assert 'IGNORED' in result and ('WORK root=1' in result)==(where=='before')
    cp.load_root(state,run,1)
    check('SIGKILL '+where+' atomic link, correct recovery')

with cp.directory(base) as fd:
    def publish(name):
        cp.publish(base/name,fd,lambda f:f.write(b'test'))
    old=(base/f).read_bytes()
    expect_failure('no clobber',lambda:publish(f),'File exists')
    assert (base/f).read_bytes()==old
    with patch('os.fsync',side_effect=OSError(errno.ENOSPC,'simulated disk full')):
        expect_failure('disk full before commit',lambda:publish('new'),'disk full')
    assert not (base/'new').exists()

# Standalone negative cases for process exit and protocol. No production flags to inject errors.
for mode in ('nonzero','partial','badfp'):
    exe=Path('fake-'+mode)
    exe.write_text('#!/bin/sh\nif [ "$1" = --preflight ]; then\n'+
        ('exit 2\n' if mode=='badfp' else 'printf "F8A_R2_WORKER_V1\\t2048\\t0x1.ccf6be37de93bp-3\\n"\nexit 0\n')+
        'fi\nprintf "F8A_R2_ROOT_V1\\t0\\n"\nexit '+('9' if mode=='nonzero' else '0')+'\n')
    exe.chmod(0o700)
    state=Path('state-'+mode)
    call('start',state,'--limit','1',exe=exe)
    assert not list(state.glob('*.ckpt')) and not (state/cp.FINAL).exists()
    check('no checkpoint after '+mode+' worker response')

# Serialization test only. Use deliberately synthetic numbers in a disposable sandbox.
# No production run manifest or valid real computation is constructed here.
with tempfile.TemporaryDirectory() as d:
    path=Path(d)
    fixture=Path('fixture.tsv').read_bytes()
    data=fixture.splitlines(keepends=True)
    by_root=[[] for _ in cp.ROOTS]
    for row in data[2:-1]:
        by_root[int(row.split(b'\t')[0])].append(row)
    for i,rows in enumerate(by_root):
        counts=[0,0,0]
        low=min((r.split(b'\t')[8] for r in rows),key=lambda s:float.fromhex(s.decode()))
        for r in rows:counts[int(r.split(b'\t')[7])-1]+=1
        body=(f'F8A_R2_ROOT_V1\t{i}\n'.encode()+b''.join(rows)+
              ('END_ROOT\t%d\t%d\t%d\t'%tuple(counts)).encode()+low+b'\n')
        (path/cp.filename(i)).write_bytes(cp.envelope('synthetic',i,body))
    done=cp.scan(path,'synthetic')
    with cp.directory(path) as fd:
        def finish():
            with contextlib.redirect_stdout(io.StringIO()):
                cp.finish(path,fd,'synthetic',done)
        last=done.pop(2047)
        expect_failure('synthetic missing last root',finish,'incomplete coverage')
        assert not (path/cp.FINAL).exists()
        done[2047]=last
        with patch.object(vt,'inspect',side_effect=ValueError('forced rejection')):
            expect_failure('final verifier rejects before publication',finish,'forced rejection')
        assert not (path/cp.FINAL).exists()
        finish()
        out=path/cp.FINAL
        assert out.read_bytes()==fixture
        before=out.stat()
        finish()
        assert out.stat().st_ino==before.st_ino and out.stat().st_mtime_ns==before.st_mtime_ns
        check('synthetic 2048-root merge: exact 2050 rows and footer, idempotent finalization')
        overwrite(out,fixture[:-2])
        expect_failure('damaged existing final never silently replaced',finish,'differs from checkpoints')
print('checks',n,'passed; complete merge used synthetic records only')
