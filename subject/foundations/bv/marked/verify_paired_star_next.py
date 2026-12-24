#!/usr/bin/env python3
"""Independent symbolic branch identity and real-branch fibre controls."""
from itertools import product
import mpmath as mp
import sympy as s

A,B,C,r,q=s.symbols("A B C r q",positive=True)
b1=C*r*q
b2=C*(1-r)*(1-q)
d1=A*q+B*r
d2=A*(1-q)+B*(1-r)
D=b1*d2+d1*(b2+d2)
claimed=A*(A+C)*q*(1-q)+B*(B+C)*r*(1-r)+A*B*(q*(1-r)+r*(1-q))
assert s.expand(D-claimed)==0
assert s.expand(s.Poly(D,r).nth(2)+B*(B+C))==0
assert s.expand(D.subs(r,0)-A*q*((A+C)*(1-q)+B))==0
assert s.expand(D.subs(r,1)-A*(1-q)*((A+C)*q+B))==0
print("exact discriminant, endpoint and quadratic identities: PASS")

mp.mp.dps=45
params=product(((1,2,3),(3,4,1)),((1,4),(2,3)),((1,5),(4,7)))
checks=0
for (A,B,C),(rn,rd),(qn,qd) in params:
    r,q=mp.mpf(rn)/rd,mp.mpf(qn)/qd
    b1=C*r*q
    b2=C*(1-r)*(1-q)
    d1=A*q+B*r
    d2=A*(1-q)+B*(1-r)
    DD=b1*d2+d1*(b2+d2)
    chart=4*(-mp.sqrt(b2/d1)*mp.atan(mp.sqrt(d1/b1))/d2
             +mp.sqrt(DD)*mp.atan(mp.sqrt(DD/(b1*b2)))/(d1*d2)
             -mp.sqrt(b1/d2)*mp.atan(mp.sqrt(d2/b2))/d1)
    # Integrate the exact first-face primitive, rather than
    # reimplementing the closed angular primitive in (1).
    direct=mp.quad(lambda b:
        2/mp.sqrt(d1*(b2+d2*b))
        *mp.atan(mp.sqrt(d1*(1-b)/b1)),[0,1])
    assert abs(chart-direct)<mp.mpf("1e-39")
    checks+=1
print("closed three-term real-branch vs one-angle quadratures:",checks)
