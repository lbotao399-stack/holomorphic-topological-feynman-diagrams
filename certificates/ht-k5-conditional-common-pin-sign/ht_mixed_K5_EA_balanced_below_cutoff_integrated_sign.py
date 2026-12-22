from fractions import Fraction as F
from math import factorial

def elower(x,N):return sum(x**n/factorial(n) for n in range(N+1))
def ch(r):return (r+1/r)/2
rleft=F(149709,100000)
T=lambda r:r-1/r+(r*r-r)/(r**3+1)
assert 1-F(1,100000)<T(rleft)<1
assert ch(F(603,200))<F(17,10)
assert ch(F(4,3))==F(25,24)
assert elower(F(4),7)>49
assert elower(F(9,4),6)>9
assert elower(F(8,5),4)>F(361,81)
assert (F(5,7)**4)<F(27,100)
assert F(4)*F(9,4)*F(8,5)*F(27,100)*(1+8*F(27,100))<13
assert 2*(ch(F(9,4))+F(1,4))/F(3,4)<F(9,2)
assert (F(5,11)**3)*(F(2,9)**3)>F(1,1000)
lam=ch(F(49,25))-1
assert lam*lam+F(3,2)*lam>F(11,10)**4/4
assert F(11,10)-F(5,6)>F(1,4)
assert F(1,99999)<F(1,52000)
print('exact matched below-cutoff integrated k0+k1 sign margins passed')
