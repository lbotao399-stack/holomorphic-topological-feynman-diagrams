#!/usr/bin/env python3
"""Validate exact recorded intervals, stable data hashes where present, and signs."""
import hashlib,json,sys
from fractions import Fraction as F
from pathlib import Path
D=Path(sys.argv[1])
M=json.loads(Path(__file__).with_name("final_receipt.json").read_text())
B=[]
for k in range(8):
    name=f"newton{k}.moments.90-95-95-110.json"
    raw=(D/name).read_bytes(); A=json.loads(raw)
    assert A["k"]==k and A["orders"]==[90,95,95,110]
    assert A["tensorSHA"]==M["sha256"][f"newton{k}.json"]
    assert A["nodeSHA"]==M["sha256"]["nodes.json"]
    radius=sum(map(F,A["analytic"]))+F(A["arithmetic"])
    center=F(A["center"]); lo,hi=F(A["lower"]),F(A["upper"])
    assert (lo,hi)==(center-radius,center+radius)
    if D.name=="receipts":
        assert hashlib.sha256(raw).hexdigest()==M["sha256"][name]
        l,h=map(F,M["newton"][k]);assert l<=lo<=hi<=h
    else:
        for suffix in [".json",".json.envelope.json"]:
            q=f"newton{k}"+suffix
            assert hashlib.sha256((D/q).read_bytes()).hexdigest()==M["sha256"][q]
    B.append((lo,hi))
assert all(a>0 for a,b in B[:2]) and all(b<0 for a,b in B[2:])
for r,sgn in [(358,1),(359,-1),(F(1794,5),1),(F(3589,10),-1)]:
    x=F(1);lo=hi=0
    for k,(u,v) in enumerate(B):
        assert x>=0
        lo+=x*u;hi+=x*v;x*=F(r-1-k,k+1)
    assert lo>0 if sgn>0 else hi<0
print("Verified directed coefficient receipts and both integer and real brackets.")
