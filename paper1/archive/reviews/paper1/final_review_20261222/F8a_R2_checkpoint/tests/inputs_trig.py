"""Check input mutation handling, the block matrix and trig samples with Arb."""
import struct,subprocess
from pathlib import Path
from fractions import Fraction as F
from flint import arb as A,arb_mat,ctx
assert __debug__
ctx.prec=220
T=float.fromhex('0x1.ccf6be37de93bp-3')
print('R2 minus target',F(T)-F('0.22508'),'nearest minus target',F(.22508)-F('0.22508'))
assert F(T)>F('0.22508')
bits=Path('qh_slab_inputs_r2.bits').read_text()
x=[struct.unpack('>d',bytes.fromhex(t))[0] for t in bits.split()[1:]]
from decimal import Decimal
import json
doc=json.loads(Path('qh_slab_inputs.json').read_text(),parse_float=Decimal)
pairs=[e for k in ['SA','SB','H'] for row in doc[k] for e in row]
assert len(pairs)==12
for i,(l,h) in enumerate(pairs):
    assert F(x[2*i])<=F(l)<=F(h)<=F(x[2*i+1])
a,b,b2,d,e,f,f2,g,h,i,j,k=[A(l).union(A(u)) for l,u in zip(x[::2],x[1::2])]
B=[[a,b,h,i],[b,d,j,k],[h,j,e,f],[i,k,f,g]]
assert x[2:4]==x[4:6] and x[10:12]==x[12:14]
for m in range(1,5):
    det=arb_mat([r[:m] for r in B[:m]]).det()
    print('Sylvester',m,det.str(16));assert det>0
print('all 24 decimal endpoints enclosed, block SPD, whitened cross norm < 1')
for tag,content,target,expected in [('wrong_bit',bits.replace('438c','438d',1),'0.22508',1),('extra',bits+'extra\n','0.22508',1),('missing',bits[:-25],'0.22508',1),('target',bits,'0.225080',2)]:
    Path('mut.bits').write_text(content)
    assert content!=bits or target!='0.22508'
    p=subprocess.run(['./certify_qh_slab_r2','mut.bits',target,'1'],capture_output=True,timeout=3)
    print(tag,p.returncode,p.stderr.decode().strip())
    assert p.returncode==expected
# Arb checks stationary points by testing actual k*pi/2 for possible membership.
for count,line in enumerate(open('trig_samples.tsv'),1):
    l,u,cl,ch,sl,sh=map(lambda s:A(float.fromhex(s)),line.split())
    for func,offset,lo,hi in [(A.cos,0,cl,ch),(A.sin,1,sl,sh)]:
        for t in (l,u):
            val=func(t)
            if not (lo<=val and val<=hi):
                print("retry near an extremum with 2400 bits",t.str(6),func.__name__)
                with ctx.workprec(2400):val=func(t)
            assert lo<=val and val<=hi,(line,val)
        assert -50<l<=u<50
        for n in range(-17,18):
            point=A.pi()*(2*n+offset)/2
            if not (point<l or point>u):
                assert lo<=(-1)**n<=hi
print('Arb endpoint and possible extrema checks',count)
