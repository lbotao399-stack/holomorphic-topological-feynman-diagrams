"""An explicit q=13/2 K5 row outside the direct evaluator, using one boundary."""
from collections import Counter
from fractions import Fraction as F
import k5_q7 as base
from halfq import gamma
from odd_three_point import _position_integral

Q=F(13,2)
q=Q-1
base.q=Q
row=(0,2,3,5,4,5,5,3,1,5)
wanted=(1,2,3,6,4,6,6,4,1,6)
assert base.direct(wanted) is None
cnt=Counter(base.orbit(tuple(x+(i in C) for i,x in enumerate(row)))
            for C in base.COTREES if 0 in C)
assert sum(cnt.values())==75 and len(cnt)==73 and cnt[wanted]==1
assert all(base.conv(a,Q,base.rules(base.K5)) for a in cnt)
pairs=[(row[i],row[i+3]) for i in range(1,4)]
b=[sum(p)-q for p in pairs]
d=row[7:]
assert base.conv(tuple(b)+d,q,base.rules(tuple(__import__('itertools').combinations(range(4),2))))
fac=F(1)/q
for x,y in pairs:
    u,ux=gamma(q-x);v,vy=gamma(q-y);w,wz=gamma(2*q-x-y)
    assert ux+vy-wz==2  # one pi per parallel pair
    fac*=u*v/w
rhs=tuple(fac*x for x in _position_integral((tuple(q-x for x in b),),tuple(q-x for x in d),q))
assert rhs==(F(145,8515584),F(0))
known={a:base.direct(a)[1] for a in cnt if a!=wanted}
ans=tuple(rhs[j]-sum(cnt[a]*known[a][j] for a in known) for j in range(2))
assert ans==(F(78607,6488064000),-F(177729,236223201280))
print("single non-direct q13 row",wanted,ans)
