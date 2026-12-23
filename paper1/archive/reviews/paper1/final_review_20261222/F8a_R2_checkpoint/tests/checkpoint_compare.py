"""Compare the bounded numerical rerun against the frozen R2 logs."""
from pathlib import Path
import hashlib
import re
import sys
assert __debug__
old=Path(__file__).resolve().parents[1]/'logs'
current=Path(sys.argv[1])
supplement=Path(sys.argv[2])
def normalize(text):
    text=re.sub(r' sec=[0-9.]+$', ' sec=<time>',text,flags=re.M)
    text=re.sub(r'enclosures in [0-9.]+s:', 'enclosures in <time>:',text)
    return re.sub(r'/tmp/tmp\.[a-zA-Z0-9]+/prep/', '<work>/prep/',text)
for source in sorted(old.iterdir()):
    name=source.name
    if name in ('compiler.log','driver.log'):
        continue  # build identity and runner report are recorded separately
    observed=supplement if name=='supplement.log' else current/name
    if name in ('upstream.log','sources.log'):
        assert normalize(source.read_text())==normalize(observed.read_text()),name
        print('same excluding elapsed seconds and scratch paths',name)
    else:
        data=observed.read_bytes()
        assert source.read_bytes()==data,name
        print('byte identical',hashlib.sha256(data).hexdigest(),name)
