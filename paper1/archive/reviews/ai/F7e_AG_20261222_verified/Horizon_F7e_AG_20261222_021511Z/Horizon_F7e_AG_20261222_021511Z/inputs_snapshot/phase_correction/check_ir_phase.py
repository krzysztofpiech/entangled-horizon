"""Reproduce the F7e infrared asymptote using the F7d grid and analytic tail bounds.
Run from this directory after F7d replay; pass the path to its directory.
"""
import os,sys,csv
from pathlib import Path
assert __debug__
folder=Path(sys.argv[1]).resolve(strict=True)
sys.path.insert(0,str(folder))
os.chdir(folder)
from arb_cover import A,ctx,read,Local,f
from flint import acb as C
ctx.prec=220
qm=f.qmin
pi=A.pi()
g,h=f.g,f.h
def amplitude(u):
    b2=A(2).log()
    nodes=[]
    for j in range(480):
        z,w=A.legendre_p_root(480,j,weight=True)
        k=(2*b2+3*b2*z).exp()
        b=(6+k)*(-(k-6)**2/4).exp()
        nodes.append((k,b,3*b2*w))
    K=(2*pi*(sum(b*b*w for k,b,w in nodes)+f.error('1e-48'))).rsqrt()
    F0=sum(b*w*C(0,-k*A(u)).exp() for k,b,w in nodes)*K
    F0=F0+C(f.error('1e-38'),f.error('1e-38'))
    return abs(F0)**2, (F0*F0).conjugate()
def objective(data):
    i,j,u,v,x,y=data
    cc=x*x+y*y
    def coeff(i,u):
        w=i+2*u
        d=w+g*(i*i+cc)
        det=d*d-4*g*g*i*i*cc
        assert det>0
        return (w*(i*i+cc)+g*(i*i-cc)**2)/det, 2*w*i/det
    a,b=coeff(i,u);d,e=coeff(j,v)
    k=b*e
    mean=a*d+k*(x*x-y*y)
    rad=((a*e+b*d)*x)**2+((a*e-b*d)*y)**2-(2*k*x*y)**2
    assert rad>0
    return h*(mean+rad.sqrt()).sqrt()
out=[]
for part,t,u in [(0,-1,0),(8,-1,.5),(15,1,1)]:
    c,C0=amplitude(u)
    original=[val[0] for val in Local(read(part),0,A(t)).data(A(-1))]
    assert 0<c<1
    for n in (34,100,1000,10000):
        q=A(2)**(-n)
        log=(qm/q).log()
        z=c/(2*pi)*log
        w=c/(4*pi*pi)*(1/q-1/qm)
        if n==34:
            i,j,U,V,x,y=original
        else:
            eps=f.error(3*qm)
            eU=f.error(log+qm)
            zC=C0*log/(2*pi)
            i,j,U,V,x,y=[a+b for a,b in zip(original,[z+eps,z+eps,w+eU,w+eU,zC.real+eps,zC.imag+eps])]
        mu=objective([i,j,U,V,x,y])
        ratio=mu/(2*h*c*q*q.log()**2)
        print(u,n,ratio.str(12), "limit", (abs(C0.real)/c).str(12),flush=True)
        out.append((u,n,c.str(16),mu.str(16),ratio.str(16)))
# At least four distinct roots established by disjoint sign brackets.
for l,r in [('0.135','0.136'),('0.405','0.406'),('0.675','0.676'),('0.944','0.945')]:
    a=amplitude(l)[1].real
    b=amplitude(r)[1].real
    assert (a>0 and b<0) or (a<0 and b>0)
    print("phase zero bracket",l,r,a.str(12),b.str(12),flush=True)
