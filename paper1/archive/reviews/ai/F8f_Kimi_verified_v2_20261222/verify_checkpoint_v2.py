"""Full, fresh numerical replay by default. Structure-only is NOT a certificate."""
if not __debug__:
    raise RuntimeError('Optimized Python (-O) is forbidden for certification')
import argparse,json,time
from pathlib import Path
from flint import arb as A
import adaptive_f8f_v2 as f
def verify(state,structure_only=False):
    s=f.load_state(Path(state))
    leaves=[v for v in s['nodes'].values() if v['status']!='split']
    assert all(v['status']=='certified' for v in leaves),'incomplete domain'
    if structure_only:
        print('STRUCTURE PASS ONLY: hashes and stored arithmetic, not fresh numerical verification',flush=True)
        return None
    t=time.monotonic();panel,q=f.panel_for_q();fresh={};bounds=[]
    for node in leaves:
        box=node['box'];keys=f.keys_for(box)
        # Re-evaluate the analytic remainder and all unique exact corners.
        rem=f.cr.calc(panel,[f.Q]+box)
        rem_u=A(rem['total_error_upper']).upper()
        assert rem_u.is_finite() and rem_u>=0
        assert A(node['remainder']['total_error_upper']).upper()>=rem_u,'stored remainder smaller than replay'
        for key in keys:
            if key not in fresh:
                p,theta=key.split(',')
                _,lb=f.cc.corner(panel,q,p,theta)
                assert lb.is_finite()
                fresh[key]=lb
            assert f.corner_lower(s['corners'][key])<=fresh[key],'stored corner overclaims replay'
        lb=(min(fresh[k] for k in keys)-rem_u).lower()
        assert lb>A(f.TARGET)
        assert A(node['lower']).lower()<=lb,'stored leaf overclaims replay'
        bounds.append(lb)
    result=dict(verified_leaves=len(leaves),fresh_corners=len(fresh),P_H_lower=min(bounds).str(35),
                state_sha256=s['state_sha256'],seconds=time.monotonic()-t)
    print('FULL REPLAY PASS',json.dumps(result),flush=True)
    return result
def main():
    p=argparse.ArgumentParser()
    p.add_argument('state')
    p.add_argument('--structure-only',action='store_true')
    a=p.parse_args()
    verify(a.state,a.structure_only)
if __name__=='__main__':main()
