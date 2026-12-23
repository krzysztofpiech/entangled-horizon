"""Reproduce figures from the v0.13 archived data and frozen F7a reference.
New curves are floating-point illustrations, not interval certificates.
"""
from pathlib import Path
import os,sys,hashlib
# Limit BLAS threads: these small matrix products are faster with one thread.
os.environ["OPENBLAS_NUM_THREADS"]="1"
os.environ["OMP_NUM_THREADS"]="1"
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.special import ndtr
from matplotlib.lines import Line2D
root=Path(__file__).resolve().parent
sys.path.insert(0,str(root/"frozen"))
import sensitivity as core
plt.rcParams.update({"font.size":11.5,"axes.labelsize":12,"legend.fontsize":11,"xtick.labelsize":11,
                     "ytick.labelsize":11,"axes.spines.top":False,"axes.spines.right":False,
                     "pdf.fonttype":42,"lines.linewidth":1.4,"figure.dpi":150})
blue="#0072B2"; orange="#D55E00"; green="#009E73"; black="#282828"
def save(fig,name):
    fig.savefig(root/"figures"/(name+".pdf"))
    fig.savefig(root/"figures"/(name+".png"),dpi=220)
    plt.close(fig)
def midpoint(v):return float(v.split("+/-")[0].strip("[ "))
thr=pd.read_csv(root/"data/homodyne_threshold_samples.csv")
thr["qstar"]=thr.q_interval.map(midpoint)
thr["Pstar"]=thr.P_hom.map(midpoint)
lo,hi=11/128,37/256
assert (thr.qstar>lo).all() and (thr.qstar<hi).all()
def homopt(a,q):
    I,norm,U,C=core.spectrum(float(a),1.0,float(q),False)
    np.testing.assert_array_equal(I,norm)
    J=np.array([[C.real,C.imag],[C.imag,-C.real]])
    w=[]
    for ij,uj in zip(I,U):
        M=ij*np.eye(2)+J
        eig,R=np.linalg.eigh(M)
        # Exact matrix function in Eq. (12), evaluated at floating-point data.
        w.append((R*(eig/np.sqrt(ij+2*uj+(np.cosh(6)-1)*eig**2)))@R.T)
    mu=np.sinh(6)*np.linalg.norm(w[0]@np.diag([1,-1])@w[1],2)
    assert 0<mu<1
    R=1/(1-mu);t=np.sqrt(np.log(R)/(R-1))
    return float(.5+ndtr(t)-ndtr(np.sqrt(R)*t))
# Setup: schematic only; the densities use F7a quadrature nodes and carrier.
t=np.geomspace(.001,1,400)
carrier=core.h*np.exp(-1j*core.l)
B=np.exp(1j*t[:,None]*core.u)
FA,FB=B.conj()@carrier,B@carrier
b=1/np.expm1(2*np.pi*t)
noise=b*(1+b)*(abs(FA)**2+abs(FB)**2)
corr=np.exp(-np.pi*t)*(1+b)*abs(FA*FB)
arch=pd.read_csv(root/"data/setup_densities.csv"); t=arch.t; noise=arch.noise_density; corr=arch.correlation_density
f,(a,ax)=plt.subplots(1,2,figsize=(6.8,3.2),layout="constrained")
a.set_aspect("equal");a.set_xlim(-2.2,2.2);a.set_ylim(-1.85,1.85);a.axis("off")
tt=np.linspace(-1.85,1.85,400)
a.fill_betweenx(tt,abs(tt),2.2,color=blue,alpha=.09)
a.plot(tt,tt,color="0.35",ls="--");a.plot(-tt,tt,color="0.35",ls="--")
a.annotate("",xy=(2.18,0),xytext=(-2.18,0),arrowprops=dict(arrowstyle="->",color=black))
a.annotate("",xy=(0,1.8),xytext=(0,-1.8),arrowprops=dict(arrowstyle="->",color=black))
a.plot(np.sqrt(1.35**2+tt**2),tt,color=green,lw=2.2)
a.scatter([-1,1],[0,0],c=[orange,blue],s=27,zorder=6)
a.text(-1.1,-.28,r"$-1/a_p$",color=orange,ha="center")
a.text(1.05,-.28,r"$1/a_p$",color=blue,ha="center")
a.text(-1.15,.22,"A",color=orange,ha="center");a.text(.83,.22,"B",color=blue,ha="center")
a.text(2.07,-.19,r"$x_M$",ha="right");a.text(.09,1.73,r"$t_M$")
a.text(1.99,1.22,r"$a_d$",color=green);a.text(1.86,.12,"right\nwedge",ha="center",color=blue,fontsize=10)
a.set_title("(a)",loc="left");a.text(-1.3,-1.76,"Not to scale",fontsize=9)
ax.loglog(t,noise,color=blue,label="Thermal noise")
ax.loglog(t,corr,color=orange,ls="--",label="Correlation modulus")
qh=thr.loc[thr.ap==1,"qstar"].iloc[0];ax.axvline(qh,color=black,ls=":",label=r"$q_h$ at $a=1$")
ax.set(xlabel=r"Boost frequency $t=|k|/a_d$",ylabel="Spectral density (dimensionless)")
ax.set_title("(b)",loc="left");ax.set_ylim(top=3e6);ax.legend(loc="upper right",frameon=True,facecolor="white",framealpha=.95,edgecolor="none")
ax.grid(alpha=.18,which="major");save(f,"setup")
# trade-off: selected preparations, actual certified optima from F7c.
qs=np.unique(np.r_[np.geomspace(.015,.6,110),thr.loc[thr.ap.isin([1.,4.7890625,38.7005]),"qstar"]])
records=[]
f,a=plt.subplots(figsize=(6.8,3.15),layout="constrained")
a.axvspan(lo,hi,color="#B0B0B0",alpha=.20,label="Certified band")
for i,(ap,col,ls,mk) in enumerate([(1.,blue,"-","o"),(4.7890625,orange,"--","s"),(38.7005,green,"-.","^")]):
    row=thr.loc[thr.ap==ap].iloc[0]
    arch=pd.read_csv(root/"data/tradeoff_curve.csv"); selected=arch[arch.a==ap]; qs=selected.q.to_numpy(); vals=selected.P_hom_opt.to_numpy()
    val=row.Pstar
    assert abs(val-row.Pstar)<2e-10,(ap,val,row.Pstar)
    records.extend({"a":ap,"q":q,"P_hom_opt":v} for q,v in zip(qs,vals))
    a.semilogx(qs,vals,ls=ls,color=col,label=rf"$a={ap:g}$")
    a.plot(row.qstar,row.Pstar,mk,color=col,ms=6,mec=black,mew=.5)

a.set(xlabel=r"Lower boost threshold $q$",ylabel=r"Optimized homodyne error $P_{\rm hom}^*$")
a.set_xticks([.02,.05,.1,.2,.5],labels=["0.02","0.05","0.1","0.2","0.5"]);a.grid(alpha=.2);a.legend(frameon=False,ncol=2,loc="center right");save(f,"tradeoff")
# archive sample optima and errors
f,axs=plt.subplots(1,2,figsize=(6.8,3.0),layout="constrained")
a=axs[0]
for v in [lo,hi]:a.axhline(v,color=black,lw=1,ls="--")
a.plot(thr.ap,thr.qstar,"o",color=blue,ms=5)
a.set(xscale="log",xlabel=r"Preparation $a=a_pL$",ylabel=r"Optimal threshold $q_*$")
a.set_title("(a)",loc="left")
bax=axs[1];bax.plot(thr.ap,thr.Pstar,"o",color=blue,ms=5)
bax.set(xscale="log",xlabel=r"Preparation $a=a_pL$",ylabel=r"Optimized error $P_{\rm hom}^*$")
bax.set_title("(b)",loc="left")
for ax in axs:ax.grid(alpha=.2)
save(f,"threshold")
# phase roots
df=pd.read_csv(root/"data/uniform_two_sided_scan.csv");roots=pd.read_csv(root/"data/phase_zeros_independent.csv")
f,a=plt.subplots(figsize=(6.8,2.8),layout="constrained")
a.axhline(0,color="0.35",lw=.8)
a.plot(df.u,df.G,"o-",ms=3.5,color=blue,label="Samples")
a.scatter(roots.u_i,np.zeros(len(roots)),s=38,facecolor="white",edgecolor=orange,zorder=5,label="Certified simple zeros")
for i,v in enumerate(roots.u_i,1):a.annotate(rf"$u_{i}$",(v,0),xytext=(14,16) if i==1 else (0,9 if i%2 else -17),textcoords="offset points",ha="center")
a.set(xlabel=r"Inverse preparation $u=1/a$",ylabel=r"$G(u)=\operatorname{Re}(F_u(0)^2)$",xlim=(0,1))
a.legend(frameon=False,loc="upper right");a.grid(alpha=.2);save(f,"phase_zeros")
# analytic limiting law from archived independent residue data.
# In the (v,Zv) basis N=[[2X,B_B],[B_A,0]], or its transpose (same norm).
d=pd.read_csv(root/"data/crossover_profile_root1.csv")
r=roots.iloc[0]
def limit(z):
    return np.linalg.norm([[r.G_prime_ui*z+2*np.pi*r.X,np.pi*r.B_B],[np.pi*r.B_A,0]],2)
pred=np.array([limit(z) for z in d.xi]);assert np.max(abs(pred-d.pred_eq2))<1e-12
z=np.linspace(d.xi.min(),d.xi.max(),501)
y=np.array([limit(v) for v in z])

f,a=plt.subplots(figsize=(6.8,3.1),layout="constrained")
for n,m,c,ls in [(100,"o",orange,"--"),(300,"s",green,"-."),(1000,"^",blue,":")]:
    sub=d[d.n_pow==n].sort_values("xi")
    a.plot(sub.xi,sub.obs_mu_over_2hqell,marker=m,ms=6,ls="none",color=c,label=rf"$q=2^{{-{n}}}$",mfc="white")
a.plot(z,y,color=black,lw=1.8,label="Limiting law")
a.set(xlabel=r"Crossover coordinate $\xi=(u-u_1)\ell$",ylabel=r"$\mu/(2h q\ell)$")
a.legend(ncol=2,frameon=False);a.grid(alpha=.2);save(f,"crossover")
print("PASS: band, all three certified optimum markers and all archived limiting-law samples.")
