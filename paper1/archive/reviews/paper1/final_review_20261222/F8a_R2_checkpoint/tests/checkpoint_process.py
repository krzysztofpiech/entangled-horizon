"""Only seven real roots. Kill this test's own coordinator during an unfinished S2 root."""
from pathlib import Path
import hashlib, os, signal, subprocess, sys, time
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import replay as cp

assert __debug__
worker=Path('worker').resolve()
command=[sys.executable,'-B',str(cp.HERE/'replay.py')]
selection='0,500,1600,1722,1800,1862,1878'
def cmd(action,state,*opts):
    return [*command,action,str(state),'--worker',str(worker),*opts]

def invoke(action,state,*opts,exitcode=3):
    p=subprocess.run(cmd(action,state,*opts),capture_output=True,text=True,timeout=100)
    assert p.returncode==exitcode,(p.returncode,p.stdout,p.stderr)
    assert 'COMPLETE ' not in p.stdout and 'PASS' not in p.stdout
    return p.stdout

def snapshot(state):
    return {f.name:(f.stat().st_ino,f.stat().st_mtime_ns,cp.digest(f)) for f in state.glob('*.ckpt')}

def interrupt(signum,state,roots):
    capture=Path(state.name+'.out')
    with capture.open('w') as stream:
        p=subprocess.Popen(cmd('start',state,'--roots',roots,'--jobs','1'),stdout=stream,stderr=subprocess.STDOUT)
        try:
            until=time.monotonic()+15
            while 'WORK root=1878' not in capture.read_text():
                assert p.poll() is None and time.monotonic()<until,capture.read_text()
                time.sleep(.01)
            time.sleep(.08)
            assert p.poll() is None and not (state/cp.filename(1878)).exists()
            # A second writer must fail while a reader may inspect committed results.
            locked=subprocess.run(cmd('resume',state,'--limit','1'),capture_output=True,text=True,timeout=5)
            assert locked.returncode==2 and 'another coordinator' in locked.stderr,locked
            live=invoke('status',state)
            assert 'no verified final' in live
            print('locked writer rejected, concurrent status',live.splitlines()[0].split(' roots=')[1])
            p.send_signal(signum)
            rc=p.wait(timeout=8)
            assert rc==(-9 if signum==signal.SIGKILL else 128+signum),(rc,capture.read_text())
        finally:
            if p.poll() is None:p.kill();p.wait()
    assert not (state/cp.filename(1878)).exists() and not (state/cp.FINAL).exists()
    print(signum.name,'exit',rc,'saved',len(snapshot(state)),'pending 1878','no final')

def rows(state):
    run=cp.sha((state/cp.MANIFEST).read_bytes())
    summary=cp.scan(state,run)
    assert len(summary)==7
    payload=[]
    for root in sorted(summary):
        stream=cp.load_root(state,run,root)[1]
        payload.extend(stream.splitlines(keepends=True)[1:-1])
    print(state.name,cp.describe(summary))
    assert tuple(cp.totals(summary).counts)==(851,189,0)
    return b''.join(payload)

paused=Path('paused')
interrupt(signal.SIGINT,Path('int'),'0,1878')
interrupt(signal.SIGTERM,Path('term'),'0,1878')
interrupt(signal.SIGKILL,paused,selection)
prior=snapshot(paused)
assert len(prior)==6
text=invoke('resume',paused,'--roots',selection,'--jobs','2')
print(text,end='')
assert text.count('WORK root=')==1 and 'WORK root=1878' in text
after=snapshot(paused)
assert all(after[k]==v for k,v in prior.items())
again=invoke('resume',paused,'--roots',selection,'--jobs','1')
assert 'WORK root=' not in again and snapshot(paused)==after
print('re-resume: 0 launches, committed files unchanged')
direct=Path('uninterrupted')
invoke('start',direct,'--roots',selection,'--jobs','2')
ref=Path('reference.tsv').read_bytes().splitlines(keepends=True)
assert ref[0]==b'F8A_LEAVES_R2\tINCOMPLETE\n'
expected=b''.join(ref[2:])
assert len(ref)==1042 and rows(paused)==expected==rows(direct)
assert not (direct/cp.FINAL).exists()
print('1040 real rows: resumed == uninterrupted == pre-change R2, sha256',hashlib.sha256(expected).hexdigest())
