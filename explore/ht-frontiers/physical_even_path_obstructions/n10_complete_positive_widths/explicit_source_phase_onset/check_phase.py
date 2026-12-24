#!/usr/bin/env python3
"""Exact 2^63 positive-source phase test from limiting and direct compact drift boxes."""
import json,sys,hashlib
from fractions import Fraction as F
from pathlib import Path
raw=Path(sys.argv[1]).read_bytes()
assert hashlib.sha256(raw).hexdigest()=="830e41ce23f2285156c3564f9f365fe45aac788ecede323c78eec5c1127be8d9"
D=json.loads(raw)
U=list(map(int,json.load(open(sys.argv[2]))["rate_upper"]))
assert U==[110910901,432279029873,79754818883950,5589817901834724,153423492059635044,999557102661951568,183359111285401059,0]
r=2**63
assert r>=512 and 1+F(31,6*r)<F(6,5)
C=[(F(l)-F(u,r),F(h)+F(u,r)) for (l,h),u in zip(D['interval_coefficients'],U)]
assert C[0][1]<0 and all(a>0 for a,b in C[1:7]) and C[7][1]<0
def boundary_lower(y):
    return C[0][0]+sum(C[j][0]*y**j for j in range(1,7))+C[7][0]*y**7*(1+F(63,6*r))
Y=F(7,2)
assert boundary_lower(F(1,100))>0
assert boundary_lower(Y)>0
assert sum(j*C[j][1]*Y**(j-7) for j in range(1,7))+7*C[7][1]<0
assert sum(C[j][0] for j in range(7))+ C[7][0]*F(51,50)**7>0
print("Exact signed unimodality, two boundary brackets, source witness and upper derivative margins pass.")
