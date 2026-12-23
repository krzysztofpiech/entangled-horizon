"""Exact rational interval checks on the authenticated R1 binary64 covariance input.
Assume the two sector covariance matrices are symmetric, as in the quantum model.
No spectral-integral recomputation. In the vacuum-I convention check the full
two-mode covariance V+i*diag(J,J) > 0 by a complex 2x2 Schur complement.
"""
import struct,sys,hashlib
from fractions import Fraction as F
from pathlib import Path
class I:
 def __init__(self,l,h=None):
  self.l=F(l);self.h=F(l if h is None else h);assert self.l<=self.h
 def __add__(a,b):
  if not isinstance(b,I):b=I(b)
  return I(a.l+b.l,a.h+b.h)
 __radd__=__add__
 def __neg__(a):return I(-a.h,-a.l)
 def __sub__(a,b):return a+-asI(b)
 def __rsub__(a,b):return asI(b)+-a
 def __mul__(a,b):
  b=asI(b);p=[a.l*b.l,a.l*b.h,a.h*b.l,a.h*b.h];return I(min(p),max(p))
 __rmul__=__mul__
 def __truediv__(a,b):
  b=asI(b);assert b.l*b.h>0
  return a*I(1/b.h,1/b.l)
def asI(x):return x if isinstance(x,I) else I(x)
def matmul(a,b):
 return [[sum(a[i][k]*b[k][j] for k in range(2)) for j in range(2)] for i in range(2)]
def tr(a):return [[a[j][i] for j in range(2)] for i in range(2)]
def det(a):return a[0][0]*a[1][1]-a[0][1]*a[1][0]
def sub(a,b):return [[a[i][j]-b[i][j] for j in range(2)] for i in range(2)]
def diag_minus(a,t):return sub(a,[[I(t),I(0)],[I(0),I(t)]])
def adj(a):return [[a[1][1],-a[0][1]],[-a[1][0],a[0][0]]]
def scale(a,x):return [[a[i][j]/x for j in range(2)] for i in range(2)]
# Displayed decimals are approximate, exact positivity assertions use Fraction.
def p(name,b):
 assert b.l>0,name
 print(f'{name}: exact rational lower > 0; approx {float(b.l):.12g}')
raw=Path(sys.argv[1]).read_bytes()
assert hashlib.sha256(raw).hexdigest()=='3801a10e56cfb6269a10618ec1ead0b8ba6463c17a51ed909303bdd41de5e759'
lines=raw.decode().splitlines();assert lines[0]=='F8A_QH_BITS_V1' and len(lines)==13
ivs=[I(*(F(struct.unpack('>d',bytes.fromhex(t))[0]) for t in s.split())) for s in lines[1:]]
def mat(o):return [[ivs[o+2*i+j] for j in range(2)] for i in range(2)]
A,B,H=mat(0),mat(4),mat(8)
# True matrices are symmetric; the off-diagonal enclosures agree.
for V in [A,B]:assert (V[0][1].l,V[0][1].h)==(V[1][0].l,V[1][0].h)
for name,V in [('SA',A),('SB',B)]:
 M=diag_minus(V,1);p(f'{name}-I leading minor',M[0][0]);p(f'{name}-I determinant',det(M))
# Positivity of real covariance, equivalent to mu < 1 given SA, SB > 0.
S=sub(B,matmul(tr(H),matmul(scale(adj(A),det(A)),H)))
p('real Schur leading minor',S[0][0]);p('real Schur determinant',det(S))
# Gaussian physicality V+i*diag(J,J)>0, J=[[0,1],[-1,0]].
# inv(A+iJ)=(adj(A)-iJ)/(det(A)-1);
# Im Schur = J+H^T J H/(det(A)-1)=(1+det(H)/(det(A)-1))*J.
den=det(A)-1
p('complex A determinant',den);p('complex A leading minor',A[0][0])
Q=sub(B,matmul(tr(H),matmul(scale(adj(A),den),H)))
im=I(1)+det(H)/den
p('complex Schur leading minor',Q[0][0]);p('complex Schur determinant',det(Q)-im*im)
print('PASS: exact rational interval checks of covariance and Gaussian physicality, conditional on authenticated spectral input and covariance convention.')
