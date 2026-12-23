from fractions import Fraction as F
import math
from pathlib import Path
import mpmath as mp
def atan_bracket(x,n):
    a=sum((-1)**k*x**(2*k+1)/F(2*k+1) for k in range(n))
    b=a+(-1)**n*x**(2*n+1)/F(2*n+1)
    return min(a,b),max(a,b)
a,b=atan_bracket(F(1,5),30)
c,d=atan_bracket(F(1,239),30)
lo,hi=16*a-4*d,16*b-4*c
assert F(float.fromhex('0x1.921fb54442d18p+1'))<lo<hi<F(float.fromhex('0x1.921fb54442d19p+1'))
assert F(2**26,math.factorial(26))<F(1,2**62)
assert F(float.fromhex('0x1.ccf6be37de93bp-3'))>F('0.22508')
print('Exact rational checks: Machin pi enclosure, Taylor remainder, target: PASS')
mp.mp.dps=100
n=0
for line in Path('trig_samples.tsv').read_text().splitlines():
    l,h,cl,ch,sl,sh=[mp.mpf(float.fromhex(v)) for v in line.split()]
    for func,shift,low,high in [(mp.cos,mp.mpf(0),cl,ch),(mp.sin,mp.pi/2,sl,sh)]:
        vals=[func(l),func(h)]
        for k in range(int(mp.ceil((l-shift)/mp.pi)),int(mp.floor((h-shift)/mp.pi))+1):
            vals.append(mp.mpf((-1)**k))
        assert low<=min(vals)<=max(vals)<=high,(line,func,vals)
    n+=1
print(f'High-precision diagnostic: {n} intervals, both sin/cos incl. critical points: PASS')
