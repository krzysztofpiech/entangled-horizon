"""Referee interval reconstruction of the four Table II coefficients.
Requires python-flint 0.9.0. See residue_bounds.md for analytic budgets.
The u intervals use root_interval.py plus the analytic phase count.
No manuscript code or grid used. All calculations are scalar Arb/Acb.
"""
import platform
import flint
from flint import arb, acb, ctx
ctx.prec=180
pi=arb.pi()
n=56
rule=[arb.legendre_p_root(n,j,weight=True) for j in range(n)]
def gl(a,b):
    half=(b-a)/2
    for z,w in rule:yield (a+b)/2+half*z,w*half
def phase(x):
    s,c=x.sin_cos()
    return acb(c,s)
def sq(z):return z.real**2+z.imag**2
def err(e):return arb(0,'1e-'+str(e))
def ce(e):return acb(err(e),err(e))
def panel(k):return (arb(52).log()*k/8)-arb(2).log()

print('Python',platform.python_version(),'python-flint',flint.__version__,'bits',ctx.prec,'GL',n)
grid=[]
norm=arb(0)
for k in range(8):
    for v,w in gl(panel(k),panel(k+1)):
        x=v.exp()
        H=(6+x)*(-((x-6)**2)/4).exp()
        norm+=H**2*w
        grid.append((v,x,H*w))
K=1/(2*pi*(norm+err(22))).sqrt()
print('K_H',K)
assert K<1
t_nodes=[]
for a,b in zip([.0,.5,1,2,4,8,16],[.5,1,2,4,8,16,24]):
    # All endpoints are exactly representable dyadics.
    for t,w in gl(arb(a),arb(b)):
        t_nodes.append((w/((2*pi*t).exp()-1),w/(2*(pi*t).sinh()),[phase(t*v) for v,x,h in grid]))

def check(u):
    D=arb(0)
    for i,(v,x,h) in enumerate(grid):
        D+=h*(h*x*u+2*sum(k*(u*(x-y)).sin()/(v-z) for z,y,k in grid[:i]))
    D=(D+err(22))*K**2
    m=[arb(1)/2-D,arb(1)/2+D]
    p=[phase(-u*x)*w for v,x,w in grid]
    f=K*(sum(p)+ce(22))
    df=K*(sum(-acb(0,x)*z for z,(v,x,w) in zip(p,grid))+ce(22))
    d=(f*f).conjugate()
    assert d.real.contains(0)
    assert d.imag>0 or d.imag<0
    eps=1 if d.imag>0 else -1
    c=sq(f)
    Q=acb(0)
    I=[arb(0),arb(0)]
    for wb,wc,osc in t_nodes:
        a=K*(sum(m0*z.conjugate() for m0,z in zip(p,osc))+ce(22))
        b=K*(sum(m0*z for m0,z in zip(p,osc))+ce(22))
        Q+=wc*((a*b).conjugate()-d)
        I[0]+=wb*(sq(a)-c)
        I[1]+=wb*(sq(b)-c)
    Q+=ce(29)
    X=Q.real
    A,B=[m[j]+I[j]+err(29)-eps*Q.imag-c*arb(2).log()/pi for j in range(2)]
    tr=(2*X)**2+A**2+B**2
    disc=tr**2-4*(A*B)**2
    assert disc>0 and A+B>arb(1)/2 and not X.contains(0)
    coef=2*pi*((tr+disc.sqrt())/2).sqrt()
    gp=2*(f*df).real
    print('u',u,'1/u',1/u,'Gprime',gp)
    print('A',A,'B',B,'X',X,'2pi||N||',coef,flush=True)
    return 1/u,gp,coef

table=[(135403741458123991,7385320,-157586,364111937),
       (405994382383440058,2463088,115604,486814801),
       (675918869227304728,1479468,-62436,568227946),
       (944757360072217338,1058473,25017,608352886)]
for lo,ar,gr,cr in table:
    u=arb(2*lo+1,1)/(2*10**18)
    vals=check(u)
    for val,center,n_digits in zip(vals,[ar,gr,cr],[6,5,8]):
        assert abs(val*10**n_digits-center)<arb(1)/2
print('PASS: every rounded value in the last three columns of Table II.')
