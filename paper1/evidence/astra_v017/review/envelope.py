"""Check the envelope quadrature in the older witness at all panel heights.
The unsplit rule has a kink. On each half, take the analytic branch exp(+/-eta v).
Each half interval's rho=1.2 Bernstein ellipse is inside |Re v|<3.51, |Im v|<.39.
Hence |6+exp(v)|<40, |H0|<2000 by completing the square with cos(.78),
and |H0 exp(+/-eta v)|<1e4 when eta<.4. The sum of both Gauss errors
is below 4*(6 log 2)*1e4*1.2^(-959)/.2 < 1e-69. Above 32 use
(1+6/k) k^.4 <=1.2 k and the exponential majorant exp(-169-13(k-32)).
This tail is below 1e-70. Pad 1e-63 overall. K_H interval is independently
from infrared/root_interval.log, common positive normalization only.
The eta intervals allow for the ball hull used at 220 bits and the
small outward enlargement of an Arb radius. Check also the actual hull.
The test concerns an envelope, not a direct bound on any actual transform error.
"""
from flint import ctx,arb as A,acb
import flint
ctx.prec=220
n=480
nodes=[A.legendre_p_root(n,j,weight=True) for j in range(n)]
b=A(2).log()
K=A('0.0512401054648973992850').union(A('0.0512401054648973992851'))
def rule(l,r):
    h=(r-l)/2
    for z,w in nodes:
        v=(r+l)/2+h*z
        k=v.exp()
        yield abs(v),h*w*(6+k)*(-((k-6)**2)/4).exp()
old=list(rule(-b,5*b))
new=list(rule(-b,A(0)))+list(rule(A(0),5*b))
def apply(row,h):
    return sum(w*(h*v).exp() for v,w in row)
def compare(h):
    return K*(apply(old,h)-apply(new,h)+A(0,A('1e-63')))
print("python-flint",flint.__version__,ctx.prec,"bits")
q=A(1134519)/12500000
edges=[q]
while edges[-1]<1:edges.append(min(A(1),edges[-1]*A('1.5')))
edges.append(A(2))
for a,c in zip(edges,edges[1:]):
    rho=A('1.8')
    eta=(c-a)/2*((rho-1/rho)/2)
    top=abs(acb(A(0),(-eta).union(eta)).imag).upper()
    assert eta<A('.4') and top<A('.4')
    print("ideal eta",eta.str(12),"old - split",compare(eta).str(14),
          "Arb height",top.str(12),"old - split",compare(top).str(14))
