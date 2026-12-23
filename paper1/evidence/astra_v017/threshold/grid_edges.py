"""Check 256 anchor and UV bounds, and the two derivative signs, from F7d grid.bin.
Run python grid_edges.py path/to/grid.bin after regenerating the published grid.
This check is conditional on the supplied spectral enclosure grid and its budgets.
Unlike the submitted evaluators, substitute fixed z first, then evaluate in local t.
"""
import platform, sys, struct, hashlib
import flint
from flint import ctx, arb as A, arb_series as S, arb_poly as P
ctx.prec=220
ctx.cap=2
pi=A.pi()
g,h=A(6).cosh()-1,A(6).sinh()
ep=(-pi).exp()
signature="f030b2ac258629bd4251e24f53245c8b0e10e5607df802112317729cc30d6667"
print(platform.python_version(), flint.__version__, ctx.prec)
with open(sys.argv[1],"rb") as fp:
    grid=fp.read()
print("grid.bin SHA256",hashlib.sha256(grid).hexdigest())
assert hashlib.sha256(grid).hexdigest()==signature
assert len(grid)==16*68*6*33*16*16

def fixed_z(block,panel,z):
    # At panel coordinate z in [-1,1], enclose each function and its z derivative.
    # Grid order: block, panel, six quantities, z power, t power, endpoint.
    scale=A(2)**(34-panel//2)
    result=[]
    for j in range(6):
        base=((block*68+panel)*6+j)*33*16*16
        pairs=struct.iter_unpack('<dd',grid[base:base+33*16*16])
        c=[A(l).union(A(r)) for l,r in pairs]
        val,der=[],[]
        for k in range(16):
            p=P(c[k::16])
            val.append(p(z))
            der.append(p.derivative()(z))
        result.append((P(val),P(der),scale if j in (2,3) else A(1)))
    def eval_t(t):
        return [S([(v(t)+A(0,"1e-17"))*s,(d(t)+A(0,"1e-16"))*s],2)
                for v,d,s in result]
    return eval_t

def mu(data):
    ia,ib,ua,ub,x,y=data
    r2=x*x+y*y
    def coeff(i,u):
        w=i+2*u
        d0=w+g*(i*i+r2)
        d=d0*d0-4*g*g*i*i*r2
        if not (w[0]>0 and d[0]>0): raise ArithmeticError
        return (1-w*d0/d)/g,2*w*i/d
    a,b=coeff(ia,ua)
    c,d=coeff(ib,ub)
    m=a*c+b*d*(x*x-y*y)
    rad=((b*c+a*d)*x)**2+((b*c-a*d)*y)**2-(2*b*d*x*y)**2
    if not rad[0]>0: raise ArithmeticError
    v=m+rad.sqrt()
    if not v[0]>0: raise ArithmeticError
    return h*v.sqrt()

def uv(data):
    a,b=data[0][0],data[1][0]
    assert a>0 and b>0
    a,b=a.upper().sqrt(),b.upper().sqrt()
    def f(j,k):
        r=(j+ep*k)**2
        return r/(1+g*r)
    return h*(f(a,b)*f(b,a)).sqrt()

def signed_slope(fn,left,right,sign,scale,depth=0):
    assert depth<=18
    try:
        m=mu(fn(left.union(right)))
        d=sign*scale*m[1]
        if d>0:
            return d.lower(),1
    except ArithmeticError:
        pass
    mid=(left+right)/2
    a,n=signed_slope(fn,left,mid,sign,scale,depth+1)
    b,k=signed_slope(fn,mid,right,sign,scale,depth+1)
    return min(a,b),n+k

# p=60: [1/16,3/32], d=1/64. p=62: [1/8,3/16], d=1/32.
# p=67 at z=1 is q=1. The 16 local t subintervals per block partition u.
gaps,anchors=[],[]
slopes=[[],[]]
for block in range(16):
    ref=fixed_z(block,60,A(1))
    top=fixed_z(block,67,A(1))
    edge_l=fixed_z(block,60,A(1)/2)
    edge_r=fixed_z(block,62,-A(3)/8)
    for j in range(16):
        lo,hi=A(j-8)/8,A(j-7)/8
        t=lo.union(hi)
        anchor=mu(ref(t))[0].lower()
        assert anchor>A("0.1")
        gap=(anchor-uv(top(t))).lower()
        assert gap>A("0.001880")
        anchors.append(anchor)
        gaps.append(gap)
        slopes[0].append(signed_slope(edge_l,lo,hi,1,64))
        slopes[1].append(signed_slope(edge_r,lo,hi,-1,32))
    print("block",block,"passed",flush=True)
print("slabs",len(anchors),"min anchor lower",min(anchors),"min gap lower",min(gaps))
for name,rows in zip(("left +dmu/dq","right -dmu/dq"),slopes):
    print(name,"leaves",sum(k for d,k in rows),"min lower",min(d for d,k in rows))
