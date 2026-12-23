"""Diagnostic showing interpolation in Fig. 5. Requires check_ir.py."""
from check_ir import setup,scaled_mu
import numpy as np
setup(24)
u1=.135403741458124
for n in (100,300,1000):
    y0,y1,y2=[scaled_mu(u1+x/(n*np.log(2)),n,24) for x in [0,1,2]]
    print('n',n,'xi=1 point',float(y1),'line joining markers',float((y0+y2)/2),'difference',float((y0+y2)/2-y1))
