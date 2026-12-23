"""Check actual R2 error paths with a disposable copy built by limited.py."""
import os
from pathlib import Path
import subprocess
import sys
assert __debug__
source=Path(__file__).resolve().parents[1]
for label,env,root,expected in [
    ('fp',{'AUDIT_MAIN':'1'},0,'preflight failed'),
    ('numeric',{'AUDIT_FAIL':'1'},0,'numeric=1'),
    ('unresolved',{},1878,'failed, unresolved=')]:
    state=Path('inject-'+label)
    run=subprocess.run([sys.executable,'-B',source/'replay.py','start',state,
                        '--worker','./limited','--roots',str(root)],
                       capture_output=True,text=True,timeout=12,env={**os.environ,**env})
    print(label,'exit',run.returncode)
    print(run.stdout+run.stderr,end='')
    assert run.returncode==2 and expected in run.stderr
    assert 'SAVED' not in run.stdout and 'COMPLETE' not in run.stdout
    assert not list(state.glob('*.ckpt')) and not (state/'leaves.tsv').exists()
    assert (state/'run.json').exists()==(label!='fp')
    print('OK no checkpoint, no final trace')
