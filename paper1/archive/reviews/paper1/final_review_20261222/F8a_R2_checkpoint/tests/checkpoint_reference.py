"""Restrict the pre-checkpoint R2 main to seven roots and force global INCOMPLETE."""
from pathlib import Path
src=Path('original.cpp').read_text()
key='for (size_t idx = 0; idx < init_boxes.size(); ++idx) {'
assert src.count(key)==1
keep=' || '.join('idx=='+str(i) for i in [0,500,1600,1722,1800,1862,1878])
Path('reference.cpp').write_text(src.replace(key,key+'''
            if (!('''+keep+''')) {
                l_unres.push_back({init_boxes[idx],0});
                continue;
            }'''))
