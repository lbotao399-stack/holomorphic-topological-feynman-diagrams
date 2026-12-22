#!/usr/bin/env python3
"""Exact compact-radius arithmetic from pinned sparse majorant. No graph period."""
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
import sys

PIN = 'f0d5712e7b95b8b75e18a85a24c1be294a2eaee4bd512e4c1a077b43c3807472'
src = Path(sys.argv[1]).read_bytes()
assert sha256(src).hexdigest() == PIN
src = src.decode()
prefix, tail = src.split('Kints=', 1)
tail = 'Kints=' + tail.split('t0=F(1,512)', 1)[0]
dct = {}
exec(compile(prefix, '<pinned sparse geometry>', 'exec'), dct)
def val(k): return dct[k]

# Independent complete full-minor ledger for weighted/unweighted adjugates.
# In the pinned incidence literal held columns have strictly positive old Gram.
assert val('A0').det() > 0
full = [abs(val('det8')(cols)) for cols in val('combinations')(range(17),8)]
assert len(full)==24310 and max(full)==1 and sum(full)==6787
cut={0,1,2,3,8,9}
protected=[tuple(val('edges')[j]) for j in val('held')
           if (val('edges')[j][0] in cut)==(val('edges')[j][1] in cut)]
assert protected==[(1,9),(4,7),(6,7),(8,9)]
assert all(val('edges').index(list(pair)) in val('D')['I'] for pair in protected)

a, L = val('a'), val('L')
prod = val('prod')
assert max(v for row in val('K0') for v in row) < F(1168,1000)
assert max(val('h')) < F(27573,10**6)
assert max(val('hJ')) < F(34526,1000)
assert val('Jmax') < F(39876,10**7)
assert val('invJ') < F(1252186,1000)
assert max(val('curr0')) < F(1004,1000)
cc=max(F(a[S&~u],a[S]*prod(L[q] for q in range(4) if u&(1<<q)))
       for S in range(16) for u in range(16) if u&S==u and u.bit_count()<=2)
assert cc == F(253262517508501,36467906275558) < 7

cases = [(F(1,500),F(17,10**6),False, F(1,10**45)),
         (F(1,10**6),F(9,10**6),True, F(1,10**49))]
for rho,eps,joint,delta in cases:
    assert (1+(rho if joint else rho/1000))**8-1 < eps
    R = (1+eps)/(1-eps)
    H=(F(27573,10**6)+56*eps)/(1-eps)
    HJ=(F(34526,1000)+56*F(1253)*eps)/(1-eps)
    invJ=F(1252186,1000)*R
    assert HJ < 36 and invJ < 1300
    assert (F(1168,1000)+56*eps)/(1-eps)<2
    U=17*11*rho*R if joint else F(0)
    assert H < F(1,25)
    assert H*(1+invJ*U) < F(1,25)
    assert F(39876,10**7)*R+U < F(1,200)
    assert (F(1004,1000)+63*eps)/(1-eps)+7*(9*rho+17*11*rho)*R*joint<2
    assert (1-eps)**3 > F(1,4)
    assert delta < rho

e, old = val('e'), val('old')
K0 = [[F(1,25) if e in (i,j) else F(2) for j in range(old)] for i in range(old)]
K1 = [[F(0) if e in (i,j) else F(36,25) for j in range(old)] for i in range(old)]
dct.update(K0=K0, K1=K1, h=[F(1,25)]*old, hJ=[F(36)]*old,
           Jmax=F(1,200), invJ=F(1300), curr0=[F(2)]*old)
exec(compile(tail, '<pinned compact majorant recurrence>', 'exec'), dct)
ret, unit, old_int = val('ret'), val('unit'), val('old_int')
prod_up, factorial = val('prod_up'), val('factorial')
B=[F(0)]*8
for l in range(5):
    for k in range(8):
        for n in range(7):
            if not ret[l][k][n]: continue
            assert 1+n-l-k>=0
            B[k]+=F(ret[l][k][n],unit)*2*old_int*10**28*2**l*factorial(n)*prod_up(l,n,F(1))
ceil = lambda x: -(-x).__floor__()
want = [82970207231643828291625384,7216119684906137213818946627,
        309092908740686891970894491086,8014469987579103848539492629356,
        112484603494434616018717198447255,667428560464241505874230987773040,
        1287351512092028082212949070036550,496195443632901616270515700528286]
assert list(map(ceil,B)) == want
C = 13*10**32
assert max(B) < C
for rho,eps,joint,delta in cases:
    assert C*delta/(rho-delta)<F(1,10**9)
    print('PASS', 'joint' if joint else 'protected-four', 'rho',rho,'delta',delta,
          'fraction of coefficient budget upper',float(10**9*C*delta/(rho-delta)))
print('PASS exact ceilings', want)

