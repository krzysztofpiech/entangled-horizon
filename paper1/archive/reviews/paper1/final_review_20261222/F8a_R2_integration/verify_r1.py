#!/usr/bin/env python3
"""Check exact binary64 root/leaf topology, independent of numerical leaf evaluation."""
import csv, itertools, math, sys
from fractions import Fraction as F
from pathlib import Path
PI_HI=float.fromhex('0x1.921fb54442d19p+1')
TWO_PI=math.nextafter(2*PI_HI,math.inf)
TARGET=F('0.22508')
FIELDS=['root','path','depth','p_lo','p_hi','theta_lo','theta_hi','method','lb','cutoff']

def need(flag,msg):
    if not flag: raise ValueError(msg)

def exact(s):
    v=float.fromhex(s)
    need(math.isfinite(v),'nonfinite leaf value')
    return F(v)

def root_bounds(idx):
    i,j=divmod(idx,64)
    return (F(i,32),F(i+1,32),F(TWO_PI*j/64),F(TWO_PI*(j+1)/64))

def join(a,b):
    if a[2:]==b[2:] and a[1]==b[0]:
        return a[0],b[1],a[2],a[3]
    if a[:2]==b[:2] and a[3]==b[2]:
        return a[0],a[1],a[2],b[3]
    raise ValueError('children do not partition a rectangle exactly')

def cover_root(idx,rows):
    leaves={}
    n=0
    smallest=None
    for row in rows:
        path,depth,method,cutoff=map(int,(row['path'],row['depth'],row['method'],row['cutoff']))
        need(0<=depth<=35 and path.bit_length()==depth+1,'invalid path/depth')
        need(path not in leaves,'duplicate leaf')
        need(method in (1,2,3) and (cutoff==0 if method==1 else cutoff>0),'bad method/cutoff')
        lb=exact(row['lb'])
        need(lb>TARGET,'leaf lower bound below target')
        b=tuple(exact(row[k]) for k in FIELDS[3:7])
        need(b[0]<b[1] and b[2]<b[3],'empty or reversed rectangle')
        leaves[path]=b
        n+=1
        smallest=lb if smallest is None else min(smallest,lb)
    # Bottom-up: every nonroot path needs its sibling, no ancestor can be a leaf.
    for d in range(35,0,-1):
        for p in list(k for k in leaves if k.bit_length()==d+1):
            if p not in leaves: continue
            l=p&~1; r=l|1; parent=p//2
            need(l in leaves and r in leaves,'missing sibling')
            need(parent not in leaves,'ancestor also a leaf')
            leaves[parent]=join(leaves.pop(l),leaves.pop(r))
    need(leaves=={1:root_bounds(idx)},f'root {idx} not fully covered')
    return n,smallest

def verify(path):
    count=0; min_lb=None; nroots=0
    with open(path,newline='') as f:
        need(f.readline().rstrip('\n')=='F8A_LEAVES_R1\tCOMPLETE','not a complete run')
        r=csv.DictReader(f,delimiter='\t')
        need(r.fieldnames==FIELDS,'invalid column names')
        for idx,rows in itertools.groupby(r,key=lambda row:int(row['root'])):
            need(idx==nroots,'missing, duplicated or unordered root')
            n,lb=cover_root(idx,rows); nroots+=1; count+=n
            min_lb=lb if min_lb is None else min(lb,min_lb)
        need(nroots==2048,'incorrect number of roots')
    return count,float(min_lb)

if __name__=='__main__':
    count,lb=verify(Path(sys.argv[1]))
    print(f'TOPOLOGY PASS: roots=2048 leaves={count} min_lb={lb:.17g}; numerical leaf bounds NOT independently verified')
