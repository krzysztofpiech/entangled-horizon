#!/usr/bin/env python3
"""Verify R2 format, summary and exact binary64 coverage. No leaf arithmetic."""
from dataclasses import dataclass
from fractions import Fraction as F
import math
from pathlib import Path
import sys

PI_HI = float.fromhex('0x1.921fb54442d19p+1')
TWO_PI = math.nextafter(2 * PI_HI, math.inf)
TARGET = float.fromhex('0x1.ccf6be37de93bp-3')
FIELDS = ['root','path','depth','p_lo','p_hi','theta_lo','theta_hi','method','lb','cutoff']
CUTOFFS = {1: {0}, 2: {128,192,256,320,384}, 3: {288,352,416}}
ROOTS = 2048
MAX_DEPTH = 35

def need(ok, message):
    if not ok:
        raise ValueError(message)

def uint(s):
    need(s.isascii() and s.isdigit() and (len(s)==1 or s[0]!='0'), 'noncanonical unsigned integer')
    return int(s)

def number(s):
    """Match the exact C++ hexfloat representation. fromhex alone can round."""
    try:
        v = float.fromhex(s)
    except (ValueError, OverflowError) as exc:
        raise ValueError('invalid hexfloat') from exc
    need(math.isfinite(v) and not s.startswith('-'), 'invalid sign or nonfinite value')
    mantissa, exponent = v.hex().split('p')
    canonical = mantissa.rstrip('0').rstrip('.') + 'p' + exponent
    need(s == canonical, 'noncanonical or rounded hexfloat')
    return v

def exact(s):
    return F(number(s))

def root_bounds(idx):
    i,j = divmod(idx,64)
    return F(i,32), F(i+1,32), F(TWO_PI*j/64), F(TWO_PI*(j+1)/64)

def join(a,b):
    if a[2:] == b[2:] and a[1] == b[0]:
        return a[0],b[1],a[2],a[3]
    if a[:2] == b[:2] and a[3] == b[2]:
        return a[0],a[1],a[2],b[3]
    raise ValueError('children do not partition a rectangle exactly')

def add_leaf(fields, levels):
    """Same exact checks for standalone traces and checkpoint records."""
    need(len(fields) == len(FIELDS), 'field count')
    p,depth = map(uint,fields[1:3])
    need(depth <= MAX_DEPTH and p.bit_length()==depth+1, 'invalid path/depth')
    need(p not in levels[depth], 'duplicate leaf')
    method, cutoff = uint(fields[7]), uint(fields[9])
    need(method in CUTOFFS and cutoff in CUTOFFS[method], 'bad method/cutoff')
    lb = number(fields[8])
    need(TARGET < lb <= 0.5, 'bound incompatible with R2 acceptance')
    b = tuple(exact(s) for s in fields[3:7])
    need(b[0]<b[1] and b[2]<b[3], 'empty or reversed rectangle')
    levels[depth][p] = b
    return method,lb

def cover_root(idx, levels):
    # A binary path starts with 1. Bottom-up joins preserve exactly the union.
    for depth in range(MAX_DEPTH,0,-1):
        layer, parents = levels[depth], levels[depth-1]
        while layer:
            p, b = layer.popitem()
            need((p ^ 1) in layer, 'missing sibling')
            other = layer.pop(p ^ 1)
            need(p//2 not in parents, 'ancestor also a leaf')
            parents[p//2] = join(other,b) if p & 1 else join(b,other)
    need(levels[0] == {1: root_bounds(idx)}, f'root {idx} not fully covered')

@dataclass
class Summary:
    counts: tuple
    minimum: float
    row: tuple

def inspect(path):
    need(F(TARGET) > F('0.22508'), 'invalid production threshold')
    line = 0
    with Path(path).open('rb') as f:
        def record():
            nonlocal line
            line += 1
            raw = f.readline(512)
            need(raw.endswith(b'\n'), 'missing, truncated or overlong record')
            return raw[:-1].decode('ascii').split('\t')
        try:
            need(record() == ['F8A_LEAVES_R2','COMPLETE'], 'not a complete R2 trace')
            need(record() == FIELDS, 'invalid column names')
            idx = -1
            counts = [0,0,0]
            minimum, best = math.inf, None
            while True:
                fields = record()
                if fields[0] == 'END':
                    break
                need(len(fields) == len(FIELDS), 'field count')
                root = uint(fields[0])
                if root != idx:
                    need(root == idx+1 and root < ROOTS, 'root sequence')
                    if idx >= 0:
                        cover_root(idx,levels)
                    idx = root
                    levels = [{} for _ in range(MAX_DEPTH+1)]
                method,lb = add_leaf(fields,levels)
                counts[method-1] += 1
                if lb < minimum:
                    minimum, best = lb, tuple(fields)
            need(idx == ROOTS-1, 'missing roots')
            cover_root(idx,levels)
            need(len(fields)==6, 'invalid footer')
            need(list(map(uint,fields[1:5])) == [sum(counts),*counts], 'footer counts')
            need(number(fields[5]) == minimum, 'footer minimum')
            need(not f.read(1), 'trailing bytes')
            return Summary(tuple(counts),minimum,best)
        except ValueError as exc:
            raise ValueError(f'line {line}: {exc}') from exc

def verify(path):
    result = inspect(path)
    return sum(result.counts), result.minimum

if __name__ == '__main__':
    if len(sys.argv)!=2:
        sys.exit('Usage: python verify_topology.py leaves.tsv')
    try:
        result = inspect(sys.argv[1])
    except (ValueError, OSError) as exc:
        sys.exit(f'TOPOLOGY FAIL: {exc}')
    print(f'TOPOLOGY PASS: roots={ROOTS} leaves={sum(result.counts)} stages={result.counts} '
          f'min_lb={result.minimum:.17g} margin={result.minimum-TARGET:.17g}')
    print('Minimum record',dict(zip(FIELDS,result.row)))
    print('Numerical leaf bounds NOT independently verified.')
