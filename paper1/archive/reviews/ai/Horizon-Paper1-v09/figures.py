import csv
import matplotlib.pyplot as plt
import numpy as np
plt.rcParams.update({'font.size':10,'pdf.fonttype':42,'axes.spines.top':False,'axes.spines.right':False,'axes.spines.left':False})
blue,red='#0A6170','#B94221'
data=list(csv.DictReader(open('candidates.csv')))
fig,axes=plt.subplots(1,2,figsize=(8.6,2.85),layout='constrained')
for ax,p,title in zip(axes,['SRC','L1'],['38.7005','4.7890625']):
    for i,(label,col,marker) in enumerate([('Homodyne',blue,'o'),('Heterodyne',red,'s')]):
        a=[float(r['het' if i else 'hom']) for r in data if r['group']=='table1' and r['prep']==p and r['objective']==label.lower()]
        assert len(a)==4
        ax.scatter(np.array(a)*100,np.arange(4)+.17*i,c=col,s=42,marker=marker,label=label,zorder=3)
    ax.set(yticks=np.arange(4)+.085,yticklabels=['A   Reference','B   Weight + phase','C   Threshold','D   Joint'],ylim=(3.55,-.55),xlim=(0,33),xlabel='Error probability (%)',title='Preparation  '+title)
    ax.grid(axis='x',color='#d8dfe3')
    ax.tick_params(length=0,pad=5)
axes[0].legend(loc='lower right',frameon=False,fontsize=9)
fig.savefig('errors.pdf')
from sensitivity import recompute,errors
fig,axes=plt.subplots(1,2,figsize=(8,2.65),layout='constrained')
with open('threshold.csv','w') as f:
 out=csv.writer(f)
 out.writerow(['prep','q0','sharp','smooth'])
 for ax,p in zip(axes,['SRC','L1']):
    d=next(x for x in data if x['group']=='table1' and x['prep']==p and x['variant']=='D' and x['objective']=='homodyne')
    a,r,t,qD=[float(d[x]) for x in ['ap','r','theta','q0']]
    qs=sorted([*np.geomspace(.0025,1,81),.5/a,qD])
    vals=[[errors(*recompute(a,.5/q,r,t,.5,flag))[0] for flag in (False,True)] for q in qs]
    for q,v in zip(qs,vals):out.writerow([p,q,*v])
    for i,(name,col,ls) in enumerate([('Sharp',blue,'-'),('Smooth',red,'--')]):
        ax.semilogx(qs,np.array(vals)[:,i],ls,color=col,label=name)
    ax.axvline(.5/a,color='grey',ls=':',lw=1.5)
    ax.scatter([qD],[float(d['hom'])],s=20,color=blue,zorder=4)
    ax.set(title=p,xlabel=r'Lower threshold $q_0$',ylabel='Homodyne error')
    ax.grid(alpha=.2)
    ax.legend(frameon=False)
fig.savefig('sensitivity.pdf')
g=list(csv.DictReader(open('prep.csv')))
fig,axes=plt.subplots(1,2,figsize=(8.6,2.7),layout='constrained')
for k,c in zip('ABCD',['#636872','#cc5a28','#946a9c',blue]):
 rows=[r for r in g if r['case']==k]
 X=[float(r['ap']) for r in rows]
 axes[0].semilogx(X,[float(r['hom']) for r in rows],'.-',color=c,label=k)
axes[1].semilogx(X,[float(r['q0']) for r in rows],'.-',color=blue)
axes[0].legend(frameon=False,ncol=2)
for ax,y in zip(axes,['Homodyne error','Selected threshold (D)']):
 ax.set(xlabel=r'Preparation $a_p L$',ylabel=y)
 ax.grid(alpha=.22)
fig.savefig('preparation.pdf')
