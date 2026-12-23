"""Independent, elementary interval calculation. Run with Python 3, no dependencies.

Let x=exp(v), m(x)=(1+6/x) exp(-(x-6)^2/4-i*u*x).
We integrate either m=F_u(0)/K_H integrand or (x+12+36/x) exp(-(x-6)^2/2)
for the normalization 1/(2*pi*K_H^2). On 40 panels of half-width 1/4
covering [1/2,41/2], the closed complex disk of radius 1/2 about the
center lies in Re(x)>=1/4, |x|<=20.75, |Im(x)|<=1/2. For 0<=u<=1,
the first integrand has modulus <=25 exp(1/16+1/2)<50. The second has
modulus <=27^2*4 exp(1/8)<6000. Cauchy's coefficient bound times the
geometric tail gives total integrated error <=20*6000*2^(-88).
On x>=20.5, (x+6)^2/x<=4(x-6). Using exp(1)>2.7 the Gaussian tails
are <=4/14.5*exp(-14.5^2/4) and <=4 exp(-14.5^2/2). Each plus the
Taylor error is <10^(-21). All other operations use explicit outward
fixed-point endpoints. The only exponentials needed are at panel centers,
computed by the series at z/256 and eight squarings. The root signs
only require Re[(F_u(0)/K_H)^2]. Exhaustiveness relies on Appendix D's
separate analytic count, not the sampled endpoints.
"""
from fractions import Fraction as Q
from math import factorial, isqrt

S=10**80
N=88
def ceildiv(a,b): return -((-a)//b)
def pt(a,b=1):return (S*a//b,ceildiv(S*a,b))
def plus(a,b):return (a[0]+b[0],a[1]+b[1])
def neg(a):return (-a[1],-a[0])
def sub(a,b):return plus(a,neg(b))
def mul(a,b):
    v=[s*t for s in a for t in b]
    return (min(v)//S,ceildiv(max(v),S))
def divint(a,n):
    assert n>0
    return (a[0]//n,ceildiv(a[1],n))
def pad(a,r): return (a[0]-r,a[1]+r)
zero=pt(0)
cz=(zero,zero)
co=(pt(1),zero)
def cadd(a,b):return (plus(a[0],b[0]),plus(a[1],b[1]))
def csub(a,b):return (sub(a[0],b[0]),sub(a[1],b[1]))
def cmul(a,b):
    x,y=a
    z,w=b
    return (sub(mul(x,z),mul(y,w)),plus(mul(x,w),mul(y,z)))
def cdivint(a,n):return (divint(a[0],n),divint(a[1],n))
def scale(a,f):return (mul(a[0],f),mul(a[1],f))
def cpad(a,r):return (pad(a[0],r),pad(a[1],r))
def cexp(z):
    z=cdivint(z,256)
    assert sum(max(map(abs,a)) for a in z)<=S//2
    total=co
    for j in range(56,0,-1):
        total=cadd(co,cdivint(cmul(z,total),j))
    # Tail <=2*(1/2)^57/57!
    total=cpad(total,ceildiv(S,2**56*factorial(57)))
    for _ in range(8):total=cmul(total,total)
    return total

assert 20*6000*Q(1,2**N)+4*Q(10,27)**105 < Q(1,10**21)
assert 20*6000*Q(1,2**N)+Q(8,29)*Q(10,27)**52 < Q(1,10**21)

def integral(u,norm=False):
    # g=exp[-a(x-6)^2 - i u x], H=g/x. Taylor coefficients at c obey
    # (n+1)g[n+1]=(-2a(c-6)-iu)g[n] -2a g[n-1] and c H[n]=g[n]-H[n-1].
    assert 0<=u[0]<=u[1]<=S and (not norm or u==zero)
    a=pt(1,2 if norm else 4)
    t=mul(pt(-2),a)
    total=cz
    for j in range(40):
        c=pt(3+2*j,4)
        delta=sub(c,pt(6))
        invc=pt(4,3+2*j)
        g=cexp((neg(mul(a,mul(delta,delta))),neg(mul(c,u))))
        d=(mul(t,delta),neg(u))
        prev=h=cz
        for n in range(N+1):
            h=scale(csub(g,h),invc)
            if n%2==0:
                coeff=(cadd(cadd(scale(g,plus(c,pt(12))),prev),scale(h,pt(36)))
                       if norm else cadd(g,scale(h,pt(6))))
                total=cadd(total,cdivint(coeff,2*(n+1)*4**n))
            prev,g=g,cdivint(cadd(cmul(d,g),scale(prev,t)),n+1)
    return cpad(total,S//10**21)

def atan_inv(n):
    v=sum(Q((-1)**j,(2*j+1)*n**(2*j+1)) for j in range(64))
    w=v+Q(1,129*n**129)
    return (S*v.numerator//v.denominator,ceildiv(S*w.numerator,w.denominator))
pi=sub(mul(pt(16),atan_inv(5)),mul(pt(4),atan_inv(239)))
def fmt(a,digits):
    def one(j):
        return ('-' if j<0 else '')+str(abs(j)//10**digits)+'.'+str(abs(j)%10**digits).zfill(digits)
    base=10**(80-digits)
    return '['+one(a[0]//base)+', '+one(ceildiv(a[1],base))+']'

if __name__=='__main__':
    nn=integral(zero,True)[0]
    t=mul(mul(pt(2),pi),nn)
    k=(isqrt(S**3//t[1]),isqrt(S**3//t[0])+1)
    mass=mul(k,integral(zero)[0])
    # |log(x)| <= 1+x for x>=1/2. Integral of xH <= K_H (24 sqrt(pi)+2).
    v_abs_bound=plus(mass,mul(k,pt(50))) # sqrt(pi)<2
    assert k[0]>S//20 and k[1]<S*52//1000 and mass[1]<S and v_abs_bound[1]<4*S
    print('K_H',fmt(k,22),'integral H',fmt(mass,21),'integral |v|H at most',fmt(v_abs_bound,4))
    den=10**18
    start=(135403741458123991,405994382383440058,675918869227304728,944757360072217338)
    for j,lo in enumerate(start):
        print('u',j+1,'in',fmt((pt(lo,den)[0],pt(lo+1,den)[1]),18))
        for i in [0,1]:
            f=integral(pt(lo+i,den))
            G=mul(mul(k,k),cmul(f,f)[0])
            assert (G[0]>0 if (i+j)%2==0 else G[1]<0)
            print('  G('+('left' if i==0 else 'right')+')',fmt(G,23))
    print('PASS: all endpoint signs and Appendix C moment bounds.')
