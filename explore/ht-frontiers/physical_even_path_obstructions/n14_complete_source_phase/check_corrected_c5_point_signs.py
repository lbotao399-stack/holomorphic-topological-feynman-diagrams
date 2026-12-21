#!/usr/bin/env python3
"""Exact rational point signs for the sealed 14-loop coefficient box."""
from fractions import Fraction as F
import hashlib,json,sys
from math import comb
from pathlib import Path
assert __debug__
raw=Path(sys.argv[1]).read_bytes()
assert hashlib.sha256(raw).hexdigest()=="5aca266dd23b8d3c31bcf71a6f2643c2c482efa537f91b8092f937992198576c"
C=[tuple(map(F,v)) for v in json.loads(raw)["coefficients"]]
M=[F(1)]+[F(0)]*7
for _ in range(6):
    M=[sum(F(comb(j,k))*M[k]/(j-k+1) for k in range(j+1)) for j in range(8)]
M=[v/3**j for j,v in enumerate(M)]
def interval(w,y):
    h=[sum(comb(k,j)*w**(k-j)*y**j*M[j] for j in range(k+1)) for k in range(8)]
    return tuple(sum(C[k][i]*h[k] for k in range(8)) for i in range(2))
for w,y,s in [("0",".00231445",-1),("0",".00231803",1),("0","6.56067",1),("0","6.88007",-1),("21.7883","1",1),("23.0043","1",-1)]:
    a,b=interval(F(w)/3,F(y))
    assert a>0 if s>0 else b<0
    print(w,y,s,"PASS")
