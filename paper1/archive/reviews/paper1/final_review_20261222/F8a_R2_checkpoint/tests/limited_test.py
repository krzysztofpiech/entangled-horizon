"""Test worker faults and real partial trace serialization. Only call the limited binary."""
from pathlib import Path
import sys,subprocess,os,csv
sys.path.insert(0,str(Path.cwd()))
import verify_r2 as vt
for mode in ('normal','FAIL','SSE','MAIN'):
    env={k:v for k,v in os.environ.items() if not k.startswith('AUDIT_')}
    env.update(OMP_DYNAMIC='false',OMP_THREAD_LIMIT='2')
    if mode!='normal':env['AUDIT_'+mode]='1'
    p=Path('part_'+mode+'.tsv')
    r=subprocess.run(['./limited','qh_slab_inputs_r2.bits','0.22508','2',str(p)],env=env,
                     capture_output=True,text=True,timeout=45)
    print(mode,'exit',r.returncode,r.stderr.strip())
    assert 'PASS:' not in r.stdout
    if mode=='MAIN':
        assert r.returncode==2 and 'FP preflight failed: MXCSR' in r.stderr
        continue
    assert r.returncode==1
    info={l.split(':',1)[0].strip():l.split(':',1)[1].strip() for l in r.stdout.splitlines() if ':' in l}
    n=int(info['Total certified leaves'])
    unres=int(info['Unresolved cells'])
    numeric=int(info['Numeric failures'])
    fp=int(info['FP failure'])
    print('leaves',n,'unresolved',unres,'numeric',numeric,'fp_failure',fp)
    assert (n,unres,numeric,fp)=={'normal':(71278,239,0,0),'FAIL':(71277,240,1,0),'SSE':(0,2048,0,1)}[mode]
    if mode=='SSE':assert 'FP failure in worker 1: MXCSR' in r.stderr
    if mode=='FAIL':assert 'First numeric failure root=0 path=1 depth=0: injected' in r.stderr
    with p.open() as f:
        assert next(f)=='F8A_LEAVES_R2\tINCOMPLETE\n'
        rows=list(csv.DictReader(f,delimiter='\t'))
        assert len(rows)==n
    try:vt.verify(p)
    except ValueError as exc:
        print('incomplete trace rejected',exc)
        assert 'not a complete R2 trace' in str(exc)
    else:raise AssertionError
    if mode=='normal':
        for a in rows:
            for k in ('lb','p_lo','p_hi','theta_lo','theta_hi'):
                vt.number(a[k])
        with open(sys.argv[1]) as s:
            early=list(csv.DictReader(s,delimiter=' '))[:10]
        for a,b in zip(sorted(rows,key=lambda a:float.fromhex(a['lb']))[:10],early,strict=True):
            for k in ('root','path','depth'):assert a[k]==b[k]
            for k in ('lb','p_lo','p_hi','theta_lo','theta_hi'):
                assert float.fromhex(a[k])==float(b[k.replace('theta','t')])
        print('R2 real hex records parsed',n,'top 10 early S1 rows exact match to R1')
