#!/usr/bin/env python3
"""Exact counterexamples to two broad Gamma-ratio rules for scalar K5."""
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
from itertools import combinations
import sys
from k5_q15_geometry import orbit,converges,INC
E=tuple(combinations(range(5),2))
def d(a,n):return tuple(sum(a[i] for i in S)-n for S in INC)
def check(a,b,n,i,j,x,y,ypin):
    p=tuple(map(int,a));q=list(p);m=n//2
    assert q[i]==q[j]==m-1 and len(set(E[i])&set(E[j]))==1
    q[i]+=1;q[j]-=1;q=tuple(q)
    assert converges(p,n) and converges(q,n)
    assert orbit(q)==tuple(map(int,b))
    u=F(m-1,m-2)
    diff=tuple(t-u*s for s,t in zip(x,y))
    assert diff==ypin and any(diff)
    print("exact counterexample",n,a,b,"deficits",d(p,n),d(q,n),"defect",diff)
# Values independently evaluated in k5_q19_explicit_two_more_values.py
# and k5_q19_explicit_second_value_layer.py.
check("2288828829","2279828829",19,2,3,
      (-F(1300068741941,5180073619488768000),F(304219773,11962686510202880)),
      (-F(10274756209,40289461484912640),F(17320069481,669910444571361280)),
      (F(26210666987,824102621282304000),-F(2149995991,669910444571361280)))
# An asymmetric tip with the correct deficit-balancing direction.
B=Path(sys.argv[1]).read_bytes()
assert sha256(B).hexdigest()=="2367f16b8057524f878c690514f3cbe2567d443163158098a9b28d54e25cf530"
T={u[0]:tuple(map(F,u[-2:])) for l in B.decode().splitlines()[1:] for u in (l.split('\t'),)}
w=(1,3,3,3,3,2,4,2,2,4)
assert d(w,9)==(1,1,1,2,4)
assert ''.join(map(str,orbit(w)))=="1234333242"
check(''.join(map(str,w)),"1234432242",9,2,3,
      T["1234333242"],T["1234432242"],(-F(25603,967680),F(2767,1032192)))
