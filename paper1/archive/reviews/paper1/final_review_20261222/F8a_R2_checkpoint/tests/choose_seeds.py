"""Generate deterministic probes from rounded progress samples. Endpoints are not reused as exact."""
import re
from pathlib import Path
lines=Path('qh_slab_cert.log').read_text().splitlines()
def bounds(s):
    return [float(v) for x in re.findall(r'(?:p|th)=\[([^\]]+)\]',s) for v in x.split(',')]
with open('seeds.txt','w') as f:
    for stage,key in [(2,'lb2='),(3,' lb=')]:
        rows=[(float(m[1]),s) for s in lines if (m:=re.search(key+r'(\S+)',s))]
        accepted=sorted((lb,s) for lb,s in rows if lb>.22508)
        print('stage',stage,'sampled',len(rows),'above',len(accepted),'smallest sampled lb',accepted[0][0])
        for lb,s in accepted[:5]:
            a,b,c,d=bounds(s)
            tag='s%d_'%stage+re.search(r'(?:s2_evals=|#)(\d+)',s)[1]
            print(tag,(a+b)/2,(c+d)/2,lb, file=f)
            print(tag,s)
    print('pilot 0.96065213 2.22283387 0',file=f)
