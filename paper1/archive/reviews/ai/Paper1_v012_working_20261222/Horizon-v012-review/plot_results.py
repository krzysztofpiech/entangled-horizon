"""Render illustrative points from archived, validated datasets, not new certificates."""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
root=Path(__file__).resolve().parent
plt.rcParams.update({"font.size":10.5,"axes.spines.top":False,"axes.spines.right":False,"figure.dpi":150,"pdf.fonttype":42,"savefig.bbox":"tight"})
blue="#166c82"
orange="#b64d2f"
def save(fig,name):
    fig.savefig(root/"figures"/(name+".pdf"))
    fig.savefig(root/"figures"/(name+".png"),dpi=180)
    plt.close(fig)
df=pd.read_csv(root/"data/homodyne_threshold_samples.csv")
x=df.ap.to_numpy()
def midpoint(v):
    return float(v.split("+/-")[0].strip("[ "))
y=np.array([midpoint(v) for v in df.q_interval])
e=np.array([midpoint(v) for v in df.P_hom])
f,axs=plt.subplots(1,2,figsize=(8,3.0),layout="constrained")
a=axs[0]
a.axhspan(11/128,37/256,color=blue,alpha=.10,label="Certified band")
a.scatter(x,y,color=blue,s=23,label="Enclosed sample optima")
a.set(xscale="log",xlabel=r"Preparation $a=a_pL$",ylabel=r"Optimal threshold $q_*$")
a.legend(loc="upper right",fontsize=8,frameon=False)
a=axs[1]
a.scatter(x,e,color=blue,s=23)
a.set(xscale="log",xlabel=r"Preparation $a=a_pL$",ylabel=r"Optimal homodyne error $P_{\rm hom}^*$")
for a in axs: a.grid(alpha=.22)
save(f,"threshold")
df=pd.read_csv(root/"data/uniform_two_sided_scan.csv")
roots=pd.read_csv(root/"data/phase_zeros_independent.csv")
f,a=plt.subplots(figsize=(7.4,2.9),layout="constrained")
a.axhline(0,color="0.35",lw=.8)
a.plot(df.u,df.G,"o-",markersize=2.8,lw=.9,color=blue,label="Sampled $G(u)$ (guides between samples)")
a.scatter(roots.u_i,np.zeros(len(roots)),s=38,facecolor="white",edgecolor=orange,zorder=5,label="Certified simple zeros")
a.set(xlabel=r"Inverse preparation $u=1/a$",ylabel=r"$G(u)=\operatorname{Re}(F_u(0)^2)$",xlim=(0,1))
a.legend(fontsize=8,frameon=False)
a.grid(alpha=.22)
save(f,"phase_zeros")
df=pd.read_csv(root/"data/crossover_profile_root1.csv")
f,a=plt.subplots(figsize=(7.4,3.1),layout="constrained")
for n,m,c in [(100,"o","#ba593b"),(300,"s","#8d74a4"),(1000,"^",blue)]:
    sub=df[df.n_pow==n].sort_values("xi")
    a.plot(sub.xi,sub.obs_mu_over_2hqell,m,ms=5,color=c,label=rf"$q=2^{{-{n}}}$",fillstyle="none")
sub=df[df.n_pow==1000].sort_values("xi")
a.plot(sub.xi,sub.pred_eq2,"D",color="black",ms=3,label="Limiting law (sampled)")
a.set(xlabel=r"Crossover coordinate $\xi=(u-u_1)\ell$",ylabel=r"$\mu/(2h q\ell)$")
a.legend(ncol=2,fontsize=8,frameon=False)
a.grid(alpha=.22)
save(f,"crossover")
