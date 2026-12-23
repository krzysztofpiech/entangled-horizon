"""Evaluate five modes from regenerated covariances in the original basis."""
import csv,json,numpy as np
from scipy.linalg import eigvalsh
def rho(v,n):
    x,y=v
    den=(x+1)*(y+1)
    A=(x-y)/den
    B=(x*y-1)/den
    h=np.sqrt(np.arange(n))
    M=np.zeros((n,n))
    M[0,0]=2/np.sqrt(den)
    for j in range(2,n,2):M[0,j]=A*h[j-1]*M[0,j-2]/h[j]
    for i in range(1,n):
        M[i,1:]=B*h[1:]*M[i-1,:-1]
        if i>1:M[i]+=A*h[i-1]*M[i-2]
        M[i]/=h[i]
    return M
from scipy.optimize import minimize_scalar
def tail(v,n):
    def objective(t):
        return -n*t-.5*sum(np.log1p(-.5*(v-1)*np.expm1(t)))
    top=np.log1p(2/(max(v)-1))
    fit=minimize_scalar(objective,bounds=(0,top),method='bounded',options={'xatol':1e-15})
    assert fit.success
    return min(1,np.exp(fit.fun))
with open('bounds.csv','w') as f:
    out=csv.writer(f)
    out.writerow('prep case receiver a_det r theta N trace_E trace_S tail_E tail_S raw renormalized bound'.split())
    for row in csv.DictReader(open('candidates.csv')):
        ref=row['prep']=='SRC' and row['group']=='restricted' and row['variant']=='fixed' and float(row['theta'])>3
        if not ref and not (row['group']=='table1' and row['variant'] in ['A','D'] and row['objective']=='homodyne'): continue
        if ref:row['variant']='pi'
        V=[np.array([[row[k+'11'],row[k+'12']],[row[k+'12'],row[k+'22']]],float) for k in ['E','S']]
        n=3072
        while True:
            e,s=[tail(np.linalg.eigvalsh(v),n) for v in V]
            bound=(np.sqrt(e)+np.sqrt(s))/2+(e+s)/4
            if bound<=1e-7:break
            n+=1024
        # Construct only parity blocks in complex arithmetic.
        D=[np.linalg.eigh(v) for v in V]
        M=[rho(w,n) for w,U in D]
        traces=[np.trace(m) for m in M]
        vals=[]
        for norm in [False,True]:
            total=0.
            for k in (0,1):
                diff=np.zeros((n//2,n//2),complex)
                for i,(w,U) in enumerate(D):
                    phase=np.exp(1j*np.arctan2(U[1,0],U[0,0])*np.arange(k,n,2))
                    diff+=(-1)**i*M[i][k::2,k::2]*phase[:,None]*phase.conj()[None,:]/(traces[i] if norm else 1)
                total+=abs(eigvalsh(diff)).sum()
            vals.append(.5-total/4)
        out.writerow([row[k] for k in ['prep','variant','objective','ad','r','theta']]+[n,*traces,e,s,*vals,bound])
        f.flush()
