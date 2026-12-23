"""Cross-check two D rows with a common symplectic basis change."""
import csv,json,numpy as np
from scipy.linalg import eigvalsh
def diag(E,S):
    w,U=np.linalg.eigh(S)
    T=(U*(np.prod(w)**.25/np.sqrt(w)))@U.T
    _,R=np.linalg.eigh(T@E@T.T)
    if np.linalg.det(R)<0:R[:,0]*=-1
    T=R.T@T
    assert abs(np.linalg.det(T)-1)<1e-12
    for V in [E,S]:
        D=T@V@T.T
        assert abs(D[0,1])<1e-11
        yield D.diagonal()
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
with open('fock_check.csv','w') as f:
    out=csv.writer(f)
    out.writerow(['prep','a_det','r','theta','N','trace_E','trace_S','raw_error'])
    for row in csv.DictReader(open('candidates.csv')):
        if row['group']!='table1' or row['variant']!='D' or row['objective']!='homodyne':continue
        vs=diag(*(np.array([[row[k+'11'],row[k+'12']],[row[k+'12'],row[k+'22']]],float) for k in ['E','S']))
        E,S=[rho(v,3072) for v in vs]
        for n in [1024,2048,3072]:
            M=E[:n,:n]-S[:n,:n]
            norm=sum(abs(eigvalsh(M[k::2,k::2])).sum() for k in [0,1])
            out.writerow([row[k] for k in ['prep','ad','r','theta']]+[n,np.trace(E[:n,:n]),np.trace(S[:n,:n]),.5-norm/4])
