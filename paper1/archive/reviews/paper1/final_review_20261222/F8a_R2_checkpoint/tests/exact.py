"""No eigensolver or FP oracle. Check 2x2 inequalities over exact rationals."""
from fractions import Fraction as F
import sys,collections,hashlib
n=collections.Counter()
digest=hashlib.sha256()
for line in sys.stdin:
    digest.update(line.encode())
    kind,*vals,result=line.split()
    if result=='REJECT':
        n[kind+' rejected']+=1
        continue
    r=F(float(result))
    assert r>=0
    q=list(map(lambda s:F(float(s)),vals))
    if kind=='trace':
        a,b,c,d=q
        check=r*r>=max((a+d)**2,(a-d)**2+4*(b*b+c*c))
    else:
        assert kind=='bbp'
        a,b,d,x,y,z=q
        small=(a*d-b*b-1)*((a+x)*(d+z)-(b+y)**2-1)
        big=(2*a+x)*(2*d+z)-(2*b+y)**2
        assert small>=0 and big>0
        # F >= s. For s>0 this reduces to s^2 Delta - 4 <= 4s sqrt(delta).
        s=1-r*r
        lhs=s*s*big-4
        check=s<=0 or lhs<=0 or lhs**2<=16*s*s*small
        if r>=1:n['bbp trivial']+=1
    n[kind+' checked']+=1
    if not check:
        print('COUNTEREXAMPLE',line)
        n['violation']+=1
print('raw stream sha256',digest.hexdigest())
print(dict(n),'violations',n['violation'])
assert n['violation']==0 and not n['bbp rejected'] and not n['trace rejected']
if '--tiny' in sys.argv:
    assert n['bbp checked']==13963
else:
    assert n['trace checked']==12000 and n['bbp checked']==7245
