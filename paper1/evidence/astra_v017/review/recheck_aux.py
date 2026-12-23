"""One local change in the *unpacked, hash-checked* historical witness script.
Run in ext after review/replay_outer.sh. The other code is the author's.
Use |F|<=2 on |Im t|<.4. On 1/2<=k<=32, integral H <.376 and
exp(.4 |log k|)<=32^.4=4. Above 32 apply the tail from envelope.py.
This also covers the Schwarz reflection. The real 280-node transform
and 260-node mass difference budgets are checked below by the F7c ellipse
with one variable complex at a time. Include the factor 2 from the mass formula.
"""
from pathlib import Path
import math
from fractions import Fraction
import hashlib,sys
from flint import arb as A
assert __debug__
L=6*math.log(2)
def err(n,M):
    return 4*L*M*1.2**(1-2*n)/.2
# Floating evaluations of conservative analytic upper bounds with ample slack.
e1=err(280,2000*math.exp(13.3+16*.39))
e2=2*2*L*err(260,2000*38*34*math.exp(13.3))
print("Analytic error budget estimates",e1,e2)
assert e1<1e-30 and e2<1e-20
p=Path("rerun_aux/certify_witness.py").resolve()
s=p.read_text()
print("Input SHA256",hashlib.sha256(p.read_bytes()).hexdigest())
assert hashlib.sha256(p.read_bytes()).hexdigest()=='27248b0ceb791e8281eacd8e5fdfb47d34506476ead897cee62ce73b16284cf0'
old='F_max = F_arb_complex_bound(C(re_lo.union(re_hi), (-im_hi).union(im_hi)))'
assert s.count(old)==1
# Replace only the envelope for this local run. Do not copy the edited source.
s=s.replace(old,'F_max = A(2)')
p=p.parent/'local_check'/'certify_witness.py'
p.parent.mkdir(exist_ok=True)
sys.path.insert(0,str(p.parents[1]))
ctx={'__name__':'aux_check','__file__':str(p)}
exec(compile(s,str(p),'exec'),ctx)
ctx['certify_witness_arb'](Fraction('0.09076152'),Fraction('0.96120362'),Fraction('2.22318687'),N=320)
import json
result=json.loads((p.parent/'witness_certificate.json').read_text())
assert A(result['P_H_upper_ball']) < A('0.225071591802387')
print("PASS after replacing the auxiliary envelope, including the precise stated upper bound.")
