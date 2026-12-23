"""Independent short Arb checks for v0.17, a=1,s=3. See derivation.md.
Run unoptimized, using Python 3, python-flint 0.9.0, NumPy and SciPy.
No manuscript software, spectral tables, or witness matrices are used.
"""
import platform
from functools import lru_cache
import flint as fl, numpy as np, scipy, scipy.linalg as sl
from flint import arb as R, arb_mat as Mat, ctx
assert __debug__
ctx.prec=145
PI=R.pi()
G,H=R(6).cosh()-1,R(6).sinh()
print(platform.python_version(), fl.__version__, np.__version__,scipy.__version__)
def ball(e): return R(0,e)
@lru_cache(None)
def nodes(n):
    return [R.legendre_p_root(n,j,weight=True) for j in range(n)]
def gl(lo,hi,n):
    half=(hi-lo)/2
    for z,w in nodes(n): yield lo+half*(1+z), w*half
def fmt(x):return x.str(25)
# Nonoscillatory normalization, total positive/negative half masses via
# Abel-regularized sine kernel, and a real t Fourier transform on [0,20].
def initialize():
    vmin,vmax=-R(2).log(),R(26).log()
    assert vmax-vmin<4
    rows=[]
    for k in range(20):
        lo=vmin+(vmax-vmin)*k/20; hi=vmin+(vmax-vmin)*(k+1)/20
        assert (hi-lo)/2 < R(".1")
        for v,w in gl(lo,hi,32):
            x=v.exp(); h=(6+x)*(-((x-6)**2)/4).exp()
            rows.append((v,x,w,h))
    # Uniform absolute error for each v-integral, including both variables
    # of the unnormalised mass kernel; see derivation.md.
    assert 4*16*R('1e13')*R('.2')**64/R('.8')+R('1e-38')<R('1e-28')
    verr=ball("1e-28")
    K=(2*PI*(sum(w*h*h for v,x,w,h in rows)+verr)).rsqrt()
    L1=K*(sum(w*h for v,x,w,h in rows)+verr)
    assert 0<K<R(".1") and L1<R(".9")
    J=R(0)
    for i,(v,x,w,h) in enumerate(rows):
        J+=w*h*(w*h*x+2*sum(w1*h1*(x-y).sin()/(v-u) for u,y,w1,h1 in rows[:i]))
    d=2*K*K*(J+verr)
    four=[]
    for v,x,w,h in rows:
        s,c=x.sin_cos()
        four.append((v,K*w*h*c,-K*w*h*s))
    print("K, L1, D",fmt(K),fmt(L1),fmt(d))
    def fourier(t):
        A=B=C=D=R(0)
        for v,x,y in four:
            s,c=(v*t).sin_cos()
            A+=x*c;B+=y*s;C+=y*c;D+=x*s
        return A+B+verr,C-D+verr,A-B+verr,C+D+verr
    return (1-d)/2,(1+d)/2,fourier
MA,MB,F=initialize()
f0a,f0b,_,_=F(R(0))
f0=(f0a**2+f0b**2).sqrt()
assert R(".130")<f0<R(".131")
print("|F(0)|",fmt(f0))
# 60-point t panels, Cauchy bound for the actual (untruncated) spectra.
assert 4*20*R('1e9')/2**120+R('1e-26')<R('1e-24')
err=ball('1e-24')
def low(q):
    ia,ib=MA,MB
    n=int(float(q))+1
    assert q/n<=1
    for k in range(n):
        for t,w in gl(q*k/n,q*(k+1)/n,60):
            a,b,c,d=F(t)
            ia-=w*(a*a+b*b); ib-=w*(c*c+d*d)
    return ia+err,ib+err
def spectrum(q):
    ia,ib=low(q)
    # From q to 1 use clipped dyadic panels, then unit panels up to 20.
    cuts=[q]
    while cuts[-1]<R(".5"):cuts.append(2*cuts[-1])
    cuts += [R(i) for i in range(1,21)]
    ua=ub=x=y=R(0)
    for lo,hi in zip(cuts,cuts[1:]):
        assert 0<hi-lo and hi-lo<=R("1.00001") and hi-lo<=lo*R("1.00001")
        for t,w in gl(lo,hi,60):
            a,b,c,d=F(t); u=(-PI*t).exp()
            bose=u*u/(1-u*u)
            l=w*bose*(a*a+b*b);r=w*bose*(c*c+d*d)
            ia+=l; ib+=r; ua+=(1+bose)*l;ub+=(1+bose)*r
            x+=w*u*(1+bose)*(a*c-b*d)
            y-=w*u*(1+bose)*(a*d+b*c)
    res=tuple(z+err for z in [ia,ib,ua,ub,x,y])
    print("q, IA, IB, UA, UB, ReC, ImC",fmt(q),*(fmt(z) for z in res))
    return res
def m(t):return H*(t/((1+G*t)*(1+G))).sqrt()
def lb(m):return (1-(m/(2-m)).sqrt())/2
def exterior():
    q=R(3)/4096
    a,b,u,v,x,y=spectrum(q)
    assert a<R(".036") and R(".99")<b<1 and min(u,v)>R(".54") and (x*x+y*y).sqrt()<R(".019")
    # Check constants for all 0<q'<=q. See derivation.md.
    assert f0-4*q>R(".126") and f0+4*q<R(".134")
    assert R(".134")**2*(1/(2*PI)+q)<R(".003")
    assert 4*(PI*q).sinh()**2/q**2<40 and R(".126")**2/(40*q)>R(".54")
    assert 1+R("1.08")/R(".036")>30
    assert 1+G*(R(".99")-R(".019")-4*R(".003"))**2/R("1.012")>30
    assert 1+R("1.08")*R(4).exp()/R("1.012")>30
    mir=m(R(".055")**2/R("1.08")); assert mir<R(".61")
    fb=4*R(".39")/R("1.39")**2*(1-1/(900*R(".39")**2))
    pl=(1-(1-fb).sqrt())/2; assert pl>R(".27")
    print("all q<=3/4096: m upper, F lower, PH lower",fmt(mir),fmt(fb),fmt(pl))
    assert lb(R(".046"))>R(".421928")
    for q,goal in [(R(13)/4,".228139"),(R(16),".274996")]:
        ia,ib=low(q)
        # Uniform UV estimate via the unweighted tail and monotonicity of b.
        z=(-PI*q).exp()
        tav=(ia.sqrt()+z*ib.sqrt())**2/(1-z*z)
        muv=m(tav); pl=lb(muv)
        print("all q>=",fmt(q),"m upper, PH lower",fmt(muv),fmt(pl))
        assert pl>R(goal)
exterior()
def diagonal_pair(vals,p,theta):
    # Rebuild S,E using the 2-by-2 quadrature blocks, then symplectically
    # diagonalize them simultaneously using generalized eigenvalues.
    a,b,u,v,x,y=vals
    sn,co=theta.sin_cos(); Rot=Mat([[co,sn],[-sn,co]])
    i=Mat([[1,0],[0,1]]); Z=Mat([[1,0],[0,-1]])
    J=Mat([[x,y],[y,-x]])
    A=(Rot*(a*i+J))*(p/a).sqrt(); B=(b*i+J)*((1-p)/b).sqrt()
    S=(1+2*(p*u/a+(1-p)*v/b))*i+G*(A*A.transpose()+B*B.transpose())
    E=S+H*(A*Z*B.transpose()+B*Z*A.transpose())
    ds=S.det(); de=E.det()
    assert ds>1 and de>1 and S[0,0]>0 and E[0,0]>0
    tr=((S+E).det()-ds-de)/ds
    l=(tr-(tr*tr-4*de/ds).sqrt())/2; h=tr-l
    X=(ds*h).sqrt(); Y=X/h
    return (X,Y),(X*l,Y*h)
def fock(x,y,n):
    den=(x+1)*(y+1)
    z=(x-y)/den; v=(x*y-1)/den
    A=Mat(n,n); A[0,0]=2/den.sqrt()
    s=[R(i).sqrt() for i in range(n)]
    for i in range(1,n):
        for j in range(i%2,i+1,2):
            u=z*s[i-1]*A[i-2,j] if i>1 else R(0)
            if j: u+=v*s[j]*A[i-1,j-1]
            A[j,i]=A[i,j]=u/s[i]
    return A
def frob(A):
    return sum(A[i,j]*A[i,j] for i in range(A.nrows()) for j in range(A.ncols())).abs_upper().sqrt()
def hermitian(A):
    n=A.nrows()
    return Mat([[A[min(i,j),max(i,j)] for j in range(n)] for i in range(n)])
def block(D,par,k,dual):
    n=k//2
    A=Mat([[D[2*i+par,2*j+par] for j in range(n)] for i in range(n)])
    w,q=sl.eigh(np.array(A.tolist(),dtype=float),driver="evd")
    I=Mat([[int(i==j) for j in range(n)] for i in range(n)])
    if dual:
        # Approximate sign followed by one polynomial polar step. Use exact
        # upper-triangle mirroring, then a certified contraction as in App E.
        B=hermitian(Mat(((q*np.sign(w))@q.T).tolist()))
        W=hermitian((3*B-B*(B*B))/2)
        e=frob(W*W-I)
        val=sum(W[i,j]*A[j,i] for i in range(n) for j in range(n))/(1+e).sqrt()
        print("parity",par,"defect",fmt(e),"trace",fmt(val))
        return val
    # Independent trace-norm upper bound from a rank-one decomposition
    # plus a norm bound on the reconstruction residual.
    Q=Mat(q.tolist()); T=Mat([[R(float(w[j]))*Q[i,j] for j in range(n)] for i in range(n)])
    val=sum(abs(R(float(w[j])))*sum(Q[i,j]**2 for i in range(n)) for j in range(n))
    return val+R(n).sqrt()*frob(A-T*Q.transpose())
def tail(x,y,N):
    z=R("1.11")
    assert x>1 and y>1 and (x+1)>(x-1)*z and (y+1)>(y-1)*z
    return 2/((x+1-(x-1)*z)*(y+1-(y-1)*z)).sqrt()/z**N
def test(q,p,theta,goal=None,table=None):
    vals=spectrum(R(q))
    S,E=diagonal_pair(vals,R(p),R(theta))
    N=512 if table else 320
    print("p theta",p,theta,"diagonal S,E",*(fmt(z) for z in S+E))
    D=fock(*E,N)-fock(*S,N)
    pu=R(".5")-sum(block(D,j,320,True) for j in (0,1))/4
    print("PH upper at 320",fmt(pu))
    if goal: assert pu<R(goal)
    if table:
        err=(tail(*S,N).sqrt()+tail(*E,N).sqrt())/2
        pl=R(".5")-sum(block(D,j,N,False) for j in (0,1))/4-err
        print("PH lower at",N,fmt(pl),"projection correction",fmt(err))
        print("Table rounding holds", pl>R(table)-R("5e-11") and pu<R(table)+R("5e-11"))
test("0.09076152376839089","0.9612036241628117","2.2231869294090307","0.225071591802364","0.2250715918")
test("0.09076152","0.96120362","2.22318687","0.225071591802387")
test("0.086226424902","0.960652","2.222834",table="0.2250989545")
test("0.09076152","0.961204","2.223187",table="0.2250715918")
