from fractions import Fraction as F
from math import comb
import sympy as S
u,v,q,z = S.symbols("u v q z")
A=(1-z)*(16*q*q-12*q*z*z-36*q*z-24*q+7*z**3+21*z*z+21*z+7)
B=-24*q*q*z**3-40*q*q*z*z+16*q*q*z+14*q*z**4+46*q*z**3+34*q*z*z+2*q*z-7*z**4-20*z**3-18*z*z-4*z+1
def bern(p):
    cs=dict(S.Poly(p.subs({q:u/2,z:(5+v)/6}),u,v).terms())
    return [[sum(F(cs.get((k,l),0))*F(comb(i,k),comb(2,k))*F(comb(j,l),comb(4,l))
                 for k in range(i+1) for l in range(j+1)) for j in range(5)] for i in range(3)]
b=bern(B); p=bern(A+B/2)
assert max(map(max,b))==-F(181,24)
assert max(map(max,p))==-F(719,648)
assert F(956,5*32**3)+F(561,5*32**2)+F(8,5*32)+F(1,5)<F(3,8)
assert 3**34<2**55
assert F(2945,16)+F(1,2)<185 and F(185,176)<F(719,648)
print("PASS: exact finite-part negativity and phase 32 cutoff constants")
print("B controls:", [[str(x) for x in row] for row in b])
print("P controls:", [[str(x) for x in row] for row in p])
