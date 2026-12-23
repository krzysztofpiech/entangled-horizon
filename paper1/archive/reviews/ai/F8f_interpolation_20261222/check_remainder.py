"""Small rigorous derivative/remainder test for two Antigravity log cells.
Run with F7c certify.py on PYTHONPATH and python-flint 0.9.0.
No center or corner Helstrom value is certified here. The interval spectral
bounds depend on the previously audited F7c quadrature/truncation budgets.
"""
import json,sys,time
from pathlib import Path
from flint import arb as A, arb_series as S, ctx
import certify as f
assert __debug__
ctx.prec=220
def mat(a,b,c,d):return [[a,b],[c,d]]
def transpose(a):return list(map(list,zip(*a)))
def madd(a,b):return [[a[i][j]+b[i][j] for j in range(2)] for i in range(2)]
def smul(x,a):return [[x*y for y in row] for row in a]
def mm(a,b):return [[sum(a[i][k]*b[k][j] for k in range(2)) for j in range(2)] for i in range(2)]
def det(a):return a[0][0]*a[1][1]-a[0][1]*a[1][0]
def tr(a):return a[0][0]+a[1][1]
def inv(a):return smul(1/det(a),mat(a[1][1],-a[0][1],-a[1][0],a[0][0]))
def coeff(a,k):return [[y[k] for y in row] for row in a]
def cov(data,p,t):
    IA,IB,UA,UB,X,Y=data
    g,h=f.g,f.h
    ta=smul(1/IA.sqrt(),mat(IA+X,Y,Y,IA-X))
    tb=smul(1/IB.sqrt(),mat(IB+X,Y,Y,IB-X))
    r=mat(t.cos(),t.sin(),-t.sin(),t.cos())
    x=smul(p.sqrt(),mm(r,ta))
    y=smul((1-p).sqrt(),tb)
    noise=1+2*(p*UA/IA+(1-p)*UB/IB)
    sep=madd(mat(noise,S([0]),S([0]),noise),smul(g,madd(mm(x,transpose(x)),mm(y,transpose(y)))))
    k=mm(mm(x,mat(1,0,0,-1)),transpose(y))
    ent=madd(sep,smul(h,madd(k,transpose(k))))
    return sep,ent
def mid(x):return x.mid()
def seed(v):
    # Every A matrix point chosen via midpoints is an exact dyadic number;
    # enforce one-mode pure covariance algebraically (det=1).
    nu=det(v).sqrt()
    a=mid(v[0][0]/nu)
    b=mid(v[0][1]/nu)
    assert a>0
    return mat(a,b,b,(1+b*b)/a)
def frob2(bi,d):
    r=mm(bi,d)
    return tr(mm(r,r))
def check(datum,seed):
    v=coeff(datum,0);d=coeff(datum,1);dd=smul(2,coeff(datum,2))
    b=madd(v,smul(-1,seed))
    assert b[0][0]>0 and det(b)>0
    a2=frob2(inv(b),d).abs_upper()
    b2=frob2(inv(b),dd).abs_upper()
    # L2 norm of Gaussian second derivative divided by density.
    m=(b2/2+3*a2*a2/2).sqrt().upper()
    return m,det(b).lower()
def series(x,active=False):return S([x,A(int(active)),A(0)],3)
def calc(panel,limits):
    q,p,t=[A(x).union(A(y)) for x,y in limits]
    centers=[(A(x)+A(y))/2 for x,y in limits]
    cd=list(panel.data(centers[0]))
    cv=cov([series(a[0]) for a in cd],series(centers[1]),series(centers[2]))
    seeds=[seed(coeff(v,0)) for v in cv]
    ds=list(panel.data(q))
    out=[];total=A(0)
    for k in range(3):
        data=ds if k==0 else [series(a[0]) for a in ds]
        vv=cov(data,series(p,k==1),series(t,k==2))
        ms,dbs=zip(*(check(v,ss) for v,ss in zip(vv,seeds)))
        width=A(limits[k][1])-A(limits[k][0])
        r=(sum(ms)*width**2/32).upper()
        total+=r
        out.append(dict(variable=['q','p','theta'][k],M_S=ms[0].str(16),M_E=ms[1].str(16),
                        det_B_S=dbs[0].str(16),det_B_E=dbs[1].str(16),remainder=r.str(16)))
    return dict(limits=limits,components=out,total_error_upper=total.upper().str(16))
def main():
    before=time.monotonic()
    nodes,mass,_=f.source(A(1))
    panels=f.build(nodes,mass)
    qbounds=['0.0862264249019950','0.0862264249019954']
    q=A(qbounds[0]).union(A(qbounds[1]))
    panel=next(p for p in panels if abs(q-p.c)<p.d)
    print("Validated spectral source and panel built:",round(time.monotonic()-before,3),flush=True)
    spec=list(panel.data(q))
    print("I_A,I_B,U_A,U_B,Re C,Im C:",[x[0].str(25) for x in spec],flush=True)
    boxes=[(qbounds,['0.9641113281','0.9641418457'],['1.793990531','1.794757522']),
           (qbounds,['0.9649658203','0.9650878906'],['2.261087681','2.264155643'])]
    result=[]
    for box in boxes:
        r=calc(panel,box)
        result.append(r)
        print(json.dumps(r,indent=2),flush=True)
    Path(__file__).with_name('remainder_results.json').write_text(json.dumps(result,indent=2)+'\n')
    print("PASS: interval remainder bounds only; no corner certification or domain cover",flush=True)
if __name__=='__main__':main()
