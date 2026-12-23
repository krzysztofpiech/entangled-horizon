#!/usr/bin/env python3
"""Convert the named archived F8a sector input to a strict binary64 bit manifest.
Original JSON was written by json.dump on already enclosed binary64 endpoints.
Widen by one step and check the written decimal values against exact rationals.
"""
import argparse, hashlib, json, math, struct
from decimal import Decimal
from fractions import Fraction
from pathlib import Path
EXPECTED = '18c7e2c066e7ffe735d2e790604d64de7da6866a1fd84d5c6d37cfb02a2a1550'

def bits(x): return struct.pack('>d', x).hex()

def convert(src):
    raw=Path(src).read_bytes()
    if hashlib.sha256(raw).hexdigest()!=EXPECTED: raise ValueError('wrong source SHA256')
    doc=json.loads(raw, parse_float=Decimal)
    assert doc['q_lo']=='4311321245099757/50000000000000000'
    assert doc['q_hi']=='4311321245099763/50000000000000000'
    out=['F8A_QH_BITS_V1']
    for key in ('SA','SB','H'):
        mat=doc[key]
        if len(mat)!=2 or any(len(row)!=2 for row in mat): raise ValueError(key)
        for row in mat:
            for pair in row:
                if len(pair)!=2 or pair[0]>pair[1]: raise ValueError(pair)
                lo,hi=float(pair[0]),float(pair[1])
                lo1,hi1=math.nextafter(lo,-math.inf),math.nextafter(hi,math.inf)
                assert math.isfinite(lo1) and math.isfinite(hi1)
                assert Fraction.from_float(lo1)<=Fraction(pair[0])<=Fraction(pair[1])<=Fraction.from_float(hi1)
                assert lo1<=lo<=hi<=hi1
                out.append(bits(lo1)+' '+bits(hi1))
    return '\n'.join(out)+'\n'

if __name__=='__main__':
    p=argparse.ArgumentParser(); p.add_argument('source'); p.add_argument('destination'); a=p.parse_args()
    Path(a.destination).write_text(convert(a.source),encoding='ascii')
