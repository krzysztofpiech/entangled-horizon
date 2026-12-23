"""Cross-check all 12 sector intervals used by R2. Run with the pinned bits
file in the working directory. Reuses our independent bracket.py (see BOUNDS.md).
A first-order interval extension in q avoids cancellation in wide quadrature nodes.
This is ONLY an input check, not a check of the subdivision or of a Helstrom gap.
"""
import struct,sys,hashlib
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"threshold"))
from bracket import arb as A, spectral, thermal, h, g
p=Path("qh_slab_inputs_r2.bits")
assert hashlib.sha256(p.read_bytes()).hexdigest()=="3801a10e56cfb6269a10618ec1ead0b8ba6463c17a51ed909303bdd41de5e759"
def decode(s):
    return A(struct.unpack('>d',bytes.fromhex(s))[0])
rows=p.read_text().splitlines()
assert rows[0]=='F8A_QH_BITS_V1' and len(rows)==13
bounds=[[decode(e) for e in line.split()] for line in rows[1:]]
q=A('0.08622642490199520')
dq=A(0,A('6e-17').upper())
I,U,x,y=spectral(q)
r,b,c=thermal(q+dq)
I=[t[0]-dq*(1+b)*v for t,v in zip(I,r)]
U=[t[0]-dq*(1+b)*b*v for t,v in zip(U,r)]
x=x[0]-dq*c.real
y=y[0]-dq*c.imag
def mult(a,b):
    return [[sum(a[i][k]*b[k][j] for k in range(2)) for j in range(2)] for i in range(2)]
def T(i):
    return [[(i+x)/i.sqrt(),y/i.sqrt()],[y/i.sqrt(),(i-x)/i.sqrt()]]
def S(i,u):
    tt=mult(T(i),T(i))
    return [[(1+2*u/i)*int(a==b)+g*tt[a][b] for b in range(2)] for a in range(2)]
z=[[1,0],[0,-1]]
H=[[h*r for r in row] for row in mult(mult(T(I[0]),z),T(I[1]))]
for k,v in enumerate([r for m in (S(I[0],U[0]),S(I[1],U[1]),H) for row in m for r in row]):
    l,u=bounds[k]
    print('entry',k, v.str(24),'slack (lower,upper)',(v-l).lower().str(7),(u-v).lower().str(7))
    assert l<v and v<u
print('PASS: each independent uniform inclusion fits strictly inside its recorded binary64 interval.')
