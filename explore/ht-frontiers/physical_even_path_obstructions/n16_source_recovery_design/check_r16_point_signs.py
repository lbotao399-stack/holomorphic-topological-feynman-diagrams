#!/usr/bin/env python3
"""Exact rational point signs for the sealed 16-loop coefficient box."""
from fractions import Fraction as F
import hashlib,json,sys
from math import comb
from pathlib import Path
assert __debug__
raw=Path(sys.argv[1]).read_bytes()
assert hashlib.sha256(raw).hexdigest()=="d859fadd369da2a97df9610816d338d546916eb4d20fc47130c2f3efb6036ca0"
C=[tuple(map(F,v)) for v in json.loads(raw)["coefficients"]]
M=[F(1)]+[F(0)]*7
for _ in range(8):
    M=[sum(F(comb(j,k))*M[k]/(j-k+1) for k in range(j+1)) for j in range(8)]
M=[v/4**j for j,v in enumerate(M)]
def interval(w,y):
    h=[sum(comb(k,j)*w**(k-j)*y**j*M[j] for j in range(k+1)) for k in range(8)]
    return tuple(sum(C[k][i]*h[k] for k in range(8)) for i in range(2))
for w,y,s in [("0",".00253226",-1),("0",".00253604",1),("0","6.06861",1),("0","6.06953",-1),("6.3050275","1",1),("6.3061375","1",-1)]:
    a,b=interval(F(w),F(y))
    assert a>0 if s>0 else b<0
    print(w,y,s,"PASS")
