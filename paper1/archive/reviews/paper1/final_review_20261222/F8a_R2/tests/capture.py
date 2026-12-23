"""Instrument a disposable R2 copy only at the two norm return sites. Capture untrusted witnesses."""
from pathlib import Path
import csv,sys
s=Path('certify_qh_slab_r2.cpp').read_text()
ret='return up(up(up(1.0 + eta) * sum_abs_lam) + up(sqm * res_frob));'
assert s.count(ret)==2
block='''
    const double bound=up(up(up(1.0 + eta) * sum_abs_lam) + up(sqm * res_frob));
    {
        std::ofstream out("mat.bin",std::ios::app|std::ios::binary);
        double h[5]={double(m),double(sizeof(D[0])/sizeof(double)),eta,res_frob,bound};
        out.write((char*)h,sizeof(h));
        out.write((const char*)D.data(),D.size()*sizeof(D[0]));
        out.write((char*)V.data(),V.size()*sizeof(V[0]));
        out.write((char*)evals.data(),evals.size()*sizeof(double));
        out.close();assert(out);
    }
    return bound;
'''
Path('capture_r2.cpp').write_text(s.replace(ret,block))
driver=Path(__file__).with_name('stress.cpp').read_text().replace('certify_qh_slab_r2.cpp','capture_r2.cpp')
Path("capture.cpp").write_text(driver)
rows=list(csv.DictReader(open(sys.argv[1]),delimiter=' '))
with open('in.txt','w') as f,open('expected.txt','w') as u:
    print('header',file=f)
    for m in '23':
        trials=[r for r in rows if r['method']==m and r['pass']=='1']
        for r in [trials[0],min(trials,key=lambda r:float(r['margin']))]:
            print('{tag} {method} {trial} {scale} {p_lo} {p_hi} {t_lo} {t_hi}'.format(**r),file=f)
            print(r['tag'],r['trial'],r['lb'],file=u)
Path('mat.bin').write_bytes(b'')
