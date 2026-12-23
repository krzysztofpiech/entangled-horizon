"""Small exact checks of supplied JSON, with no claims about upstream intervals."""
from fractions import Fraction as Q
import json,sys,math
from pathlib import Path
assert __debug__
path=Path(sys.argv[1] if len(sys.argv)>1 else '../pkg') / 'evidence'
def read(name):return json.loads((path/(name+'.json')).read_text())
def bounds(x):
    v,r=map(Q,x[1:-1].split(' +/- '))
    return v-r,v+r
leaves=read('q_screen_leaves')
assert len(leaves)==84
for name,rows,l,u,target in [('IR',leaves[:44],2**-34,2**-12,'.24063956439696'),
                             ('UV',leaves[44:],3.25,16,'.22813994253425')]:
    a=Q(l)
    for row in rows:
        assert Q(row['qlo'])==a and a<Q(row['qhi'])
        a=Q(row['qhi']); m=bounds(row['mu_upper'])[1]
        assert 0<m<1 and m<(2-m)*(1-2*Q(target))**2
        assert bounds(row['P_H_lower'])[0]>Q(target)
    assert a==Q(u)
    print(name,len(rows),'contiguous leaves, reported upper m implies P strictly above',target)
r=read('IR_replay_result')
ends=['1/4096','3/8192','1/2048','3/4096']
assert len(r['complete_roots'])==len(r['complete_roots_lower'])==3
for i,x in enumerate(r['complete_roots']):
    assert x==[ends[i:i+2],['0','1'],['0','1']]
    assert bounds(r['complete_roots_lower'][i])[0]>Q('.22508007435160')
print("Three IR strip summaries cover claimed range and clear the threshold. No topology in these JSON files.")
r=read('F8f_witness_result')
pu=Q(1,2)-sum(bounds(x)[0] for x in r['nuclear_lowers'])/4
assert pu<Q('.225071591802364')
print('First witness upper from reported nuclear norm lower bounds exactly',pu)
r=read('F7c_proof_1.0')
lo=Q('.08622642490199514'); hi=Q('.08622642490199526')
for a in [r['q_interval']]+r['bracket']:
    l,u=bounds(a)
    assert lo<l<=u<hi
print("Q_h strictly contains printed interval and bracket balls.")
threshold=Q(float.fromhex("0x1.ccf6be37de93bp-3"))
from decimal import Decimal
assert Q(".22508")<threshold
print("Exact binary64 threshold",Decimal(float(threshold)))
print("Strictly above threshold in binary64 implies strictly above decimal target.")
print("Exact threshold minus target",threshold-Q('.22508'))
gap=Q('.22508')-Q('.225071591802387')
assert gap>Q('8.4e-6')
print("Conditional strict gap exceeds",gap,"=",float(gap))
print("Approximate initial rectangle of fixed-q numerical candidate",int(.960652*32)*64+int(2.222834*64/(2*math.pi)))
