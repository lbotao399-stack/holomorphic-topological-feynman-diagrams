#!/usr/bin/env python3
import json,hashlib
from fractions import Fraction as F
from pathlib import Path
raw=Path("limiting_positive_roots_receipt.json").read_bytes()
assert hashlib.sha256(raw).hexdigest()=="830e41ce23f2285156c3564f9f365fe45aac788ecede323c78eec5c1127be8d9"
A=json.loads(raw); assert F(A["interval_coefficients"][7][1])<0
D=json.loads(Path("fixed_source_receipt.json").read_text())
B=[list(map(F,p)) for p in D['newton']]
assert [l>0 for l,h in B[:2]]==[True,True] and all(h<0 for l,h in B[2:])
def I(r):
    t=F(1);lo=hi=0
    for k,(a,b) in enumerate(B):
        lo+=t*a;hi+=t*b;t*=F(r-k-1,k+1)
    return lo,hi
for r in (358,359):assert list(I(r))==list(map(F,D["brackets"][str(r)]))
assert I(358)[0]>0 and I(359)[1]<0 and 8+2*359==726
print("Checked top-degree negative and positive Q at the fixed-source r>=359 anchor via the monotone Newton theorem.")
