#!/usr/bin/env python3
"""Exact uniform finite-count phase-neighborhood arithmetic."""
from fractions import Fraction as F
from math import comb,factorial
from pathlib import Path
import sys,json,hashlib
R=json.loads(Path(sys.argv[1]).read_text())
U=json.loads(Path(sys.argv[2]).read_text())['rate_upper']
A=Path(sys.argv[3]).read_bytes()
assert hashlib.sha256(A).hexdigest()=="830e41ce23f2285156c3564f9f365fe45aac788ecede323c78eec5c1127be8d9"
D=json.loads(A)
B=[tuple(map(F,v)) for v in D['interval_coefficients']]
assert max(abs(x) for row in B for x in row)<11 and B[7][1]<0
q=[(-F(h),-F(l)) for l,h in R['newton']]
assert all(l>0 for l,h in q[2:])
assert sum(F(comb(358,k-1))*q[k][0] for k in range(1,8))>0
assert -F(R['brackets']['359'][1])*F(10**28,718**7)>F(1,512)
assert q[7][0]*F(10**28,3**7*factorial(7))>F(1,512)
assert (1+F(15,1024))**10<2 and 359>256
assert F(128,359)*max(map(int,U))+11<2**60
assert 1000+3*359<6*359
assert 2*sum(j*6**(j-1) for j in range(1,8))<2**20
assert F(2**80,2**92)<F(1,512)
print('Uniform anchor positivity at r>=359, reciprocal-gauge radius 2^-92 verified.')
