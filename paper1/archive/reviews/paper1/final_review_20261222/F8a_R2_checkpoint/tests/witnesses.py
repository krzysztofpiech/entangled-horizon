"""Check actual R2 matrix witnesses with Arb/Acb. Stream each finite block as exact binary64."""
import csv,hashlib
import numpy as np
from flint import arb as A,acb as C,arb_mat as R,acb_mat as Z,ctx
ctx.prec=180
stream=open('mat.bin','rb')
def read(n):
    v=np.fromfile(stream,dtype=np.float64,count=n)
    assert len(v)==n and np.isfinite(v).all()
    return v
def check():
    m,w,eta,res,bound=read(5)
    m,w=int(m),int(w)
    assert m in (96,160,176) and w in (1,2)
    T=R if w==1 else Z
    def load():
        raw=read(m*m*w).reshape(m,m,w).tolist()
        M=T([[A(x[0]) if w==1 else C(*x) for x in row] for row in raw])
        assert all(M[i,j].is_exact() for i in range(m) for j in range(m))
        return M
    D,V=load(),load()
    eig=list(map(A,read(m).tolist()))
    VT=V.transpose() if w==1 else V.transpose().conjugate()
    G=VT*V
    W=T([[V[i,j]*eig[j] for j in range(m)] for i in range(m)])
    E=D-W*VT
    for i in range(m):G[i,i]-=1
    def norm(a):
        return sum(abs(a[i,j]).upper()**2 for i in range(m) for j in range(m)).sqrt().upper()
    g,e=norm(G),norm(E)
    # Independent nuclear norm inequality, no near-orthogonality assumption
    b=sum(abs(eig[j])*(1+G[j,j].real) for j in range(m))+A(m).sqrt()*e
    eta,res,bound=map(lambda x:A(float(x)),(eta,res,bound))
    print('m',m,'components',w,'eta_slack',(eta-g).lower().str(7),'res_slack',(res-e).lower().str(7),'trace_slack',(bound-b).lower().str(7),flush=True)
    assert g<=eta and e<=res and b<=bound
    return w
cases=list(csv.DictReader(open('captured.txt'),delimiter=' '))
for trial,run in zip(open('expected.txt'),cases,strict=True):
    tag,i,lb=trial.split()
    assert run['tag']==tag and float(lb)==float(run['lb'])
    print('case',tag,i,lb,flush=True)
    width=1 if run['method']=='2' else 2
    for _ in range(4 if width==1 else 8):
        assert check()==width
assert len(cases)==4 and not stream.read(1)
stream.seek(0)
print('24 blocks verified, transient stream sha256',hashlib.file_digest(stream,'sha256').hexdigest())
