"""Check actual 20,000 R2 cosine sample intervals including all possible extrema."""
from flint import arb as A,ctx
assert __debug__
ctx.prec=220
extrema=[(k*A.pi(),(-1)**k) for k in range(-7,8)]
count=0
with open('kimi_cos.tsv') as samples:
    for row in samples:
        a,b,lo,hi=[A(float.fromhex(s)) for s in row.split()]
        assert -21<a<=b<21
        for t in (a,b):
            y=t.cos()
            assert lo<=y<=hi,(row,y)
        for t,value in extrema:
            if not (t<a or t>b):assert lo<=value<=hi
        count+=1
assert count==20000
print('Kimi R2 cosine samples, Arb endpoint and possible stationary point checks',count,'PASS')
