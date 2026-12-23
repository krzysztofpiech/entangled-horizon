"""Referee check for revision 0.17, Theorem 2 at u=1. See BOUNDS.md for error budgets.
Run with python-flint 0.9.0. No project code or stored spectral data are used.
"""
import platform
import flint
from flint import ctx, arb, acb, arb_series

ctx.prec = 240
ctx.cap = 2
pi = arb.pi()
h, g = arb(6).sinh(), arb(6).cosh()-1
n = 128
nodes = [arb.legendre_p_root(n,j,weight=True) for j in range(n)]
def gl(lo,hi):
    m,d = (lo+hi)/2, (hi-lo)/2
    for z, v in nodes:
        yield m+d*z, d*v

def cis(x):
    sn,cs = x.sin_cos()
    return acb(cs,sn)
def mass(z):
    return z.real**2+z.imag**2

print("Python",platform.python_version(),"python-flint",flint.__version__,"bits",ctx.prec,"order",n)
print("All radii include hand-derived budgets in BOUNDS.md.")
R = arb(0)
pw = []
for j in range(6):
    lo = arb(2)**(j-1)
    for p,w in gl(lo,min(2*lo,arb(26))):
        b = (6+p)*(-((p-6)**2)/4).exp()
        R += w*b*b/p
        pw.append((p,p.log(),w*b/p))
R += arb(0,"1e-48")
K = 1/(2*pi*R).sqrt()
assert K > arb("0.05") and K<1
L1=K*(sum(a for p,v,a in pw)+arb(0,"1e-40"))
print("K_H =", K,"integral H =",L1)
assert L1<1 and 4*L1+arb("1e-38")<4
qm=arb(2)**(-34)
print("IR upper =", 160000*h*qm*(1-qm.log()/6)**2)
assert 160000*h*qm*(1-qm.log()/6)**2 < arb("0.046")

# Eq. (6) at t=0. For the zero count one also needs the analytic phase proof.
for e in (135,136,405,406,675,676,944,945):
    u=arb(e)/1000
    err=arb(0,"1e-40")
    f=K*(sum(a*cis(-u*p) for p,v,a in pw)+acb(err,err))
    G=(f*f).real
    print("G(%d/1000)"%e,G)
    assert (G>0 if e in (135,406,675,945) else G<0)

# Appendix B, use symmetry to accumulate half the double integral.
D=arb(0)
for i,(p,v,a) in enumerate(pw):
    inner=sum(c*(p-r).sin()/(v-z) for r,z,c in pw[:i])
    D+=a*(a*p + 2*inner)
D=2*K*K*(D+arb(0,"1e-38"))
print("Nonthermal mass B minus A =",D)
wphase=[(v,a*cis(-p)) for p,v,a in pw]
def F(t):
    A,B=acb(0),acb(0)
    for v,z in wphase:
        E=cis(t*v)
        A+=z*E.conjugate()
        B+=z*E
    err=arb(0,"1e-40")
    return K*(A+acb(err,err)),K*(B+acb(err,err))

def thermal(t):
    b=1/((2*pi*t).exp()-1)
    a,c=F(t)
    return (mass(a),mass(c)),b,(1+b)*(-pi*t).exp()*(a*c).conjugate()

def spectral(q):
    # All integration bounds are for the true q within its input ball.
    assert q>arb("0.08") and q<arb("0.09")
    I=[(1-D)/2,(1+D)/2]
    U=[arb(0),arb(0)]
    C=acb(0)
    for t,w in gl(arb(0),q):
        for j,z in enumerate(F(t)):
            I[j]-=w*mass(z)
    for k in range(9):
        x=2**k*q
        for t,w in gl(x,min(2*x,arb(32))):
            rho,b,c=thermal(t)
            for j in range(2):
                I[j]+=w*b*rho[j]
                U[j]+=w*b*(1+b)*rho[j]
            C+=w*c
    E=arb(0,"1e-40")
    C+=acb(E,E)
    rho,b,c=thermal(q)
    def jet(x,y): return arb_series([x,y],2)
    I=[jet(I[j]+E,-(1+b)*rho[j]) for j in range(2)]
    U=[jet(U[j]+E,-b*(1+b)*rho[j]) for j in range(2)]
    return I,U,jet(C.real,-c.real),jet(C.imag,-c.imag)

def evaluate(q):
    I,U,x,y=spectral(q)
    r2=x*x+y*y
    def coeff(i,z):
        w=i+2*z
        d0=w+g*(i*i+r2)
        d=d0*d0-4*g*g*i*i*r2
        assert w[0]>0 and d[0]>0
        return (1-w*d0/d)/g,2*w*i/d
    (a,b),(c,d)=[coeff(i,z) for i,z in zip(I,U)]
    m0=a*c+b*d*(x*x-y*y)
    disc=((b*c+a*d)*x)**2+((b*c-a*d)*y)**2-(2*b*d*x*y)**2
    assert disc[0]>0 and m0[0]>0
    mu=h*(m0+disc.sqrt()).sqrt()
    R=1/(1-mu[0])
    t=(R.log()/(R-1)).sqrt()
    ph=(1+(t/arb(2).sqrt()).erf()-(t*(R/2).sqrt()).erf())/2
    print("q =",q,"mu =",mu[0],"dmu/dq =",mu[1],"P =",ph,flush=True)
    return mu[1]

# Rational choices identifiable from the rounded bracket in F7c_proof_1.0.json.
ql=arb(1553317180232463)/2**54
qr=arb(3106634360464927)/2**55
assert arb("0.08622642490199514") < ql < qr < arb("0.08622642490199526")
assert evaluate(ql)>arb("4.38e-19")
assert evaluate(qr)<arb("-6.50e-17")
print("Local sign bracket enclosed. Global identification requires Theorem 2's further premises.")
