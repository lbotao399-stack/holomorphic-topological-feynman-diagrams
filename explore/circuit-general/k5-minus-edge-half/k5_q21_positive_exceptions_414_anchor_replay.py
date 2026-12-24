#!/usr/bin/env python3
"""Optional exact cold reevaluation of all g=0 anchor coefficient pairs."""
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
from sys import argv
assert len(argv)==3
raw=Path(argv[1]).read_bytes()
assert sha256(raw).hexdigest()=="8d79d0124e1a1f13e76e54c9a809d892ef5d44e8a333cf14c083e58a5b0d7808"
records=[z.split() for z in raw.decode("ascii").splitlines()]
assert len(records)==414 and len({z[0] for z in records})==414
name=argv[2];S=Path(name).read_text()
T=S.replace("N=19;q=F(N,2)","N=21;q=F(N,2)")
assert T!=S and S.count("N=19;q=F(N,2)")==1
M={"__name__":"q21_direct_engine"}
exec(compile(T,name,"exec"),M)
for s,p,q in records:
 a=tuple(int(x,16) for x in s);x=(F(p),F(q));seen=set()
 for j in sorted(M["delta_context"](a)):
  if j[0]!=0:break
  k=j[1:3]
  if k in seen:continue
  z=M["_delta_eval"](*j[:-1])
  assert z==x,(s,z,x)
  seen.add(k)
  if len(seen)==2:break
 assert len(seen)==2
print("verified two independent g=0 local configurations on all",len(records),"anchors")
