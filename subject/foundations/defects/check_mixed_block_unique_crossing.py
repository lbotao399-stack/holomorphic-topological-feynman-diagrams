import sympy as S
from fractions import Fraction as F
piup=F(22,7); elo=F(8,3)
D=F(2,3)+F(5,12)*(F(1,3)+5*piup/16)
def rem(R):return D/R+F(4,3)/(R*R)
def slope(R):return (F(2,3)+F(5,8)/elo)/R+F(8,45)*((1+1/R)*7*piup/(24*elo)+F(10,3)/R)
assert rem(F(6))<F(4,9)*F(7,10)
assert rem(F(27,4))<F(2,9)
assert rem(F(8))<F(2,9)
a=F(9,20); Rmin=F(73,10)
assert rem(Rmin)<F(4,9)*(a-a**3/6)
assert F(19,20)*F(2,9)>rem(F(7))
assert F(19,20)*(F(17,45)-F(8,3*49))>slope(F(7))
m=F(17,45)-F(8,3*49)-slope(F(7))
print("K'/pi^2 strict central margin >",float(m))
print("center ±9/20 sign gap >",float(F(4,9)*(a-a**3/6)-rem(Rmin)))
print("robust high-frequency sign gap >",float(F(19,20)*F(2,9)-rem(F(7))))
assert S.integrate(S.sin(S.Symbol('v'))**2/4,(S.Symbol('v'),0,S.pi))==S.pi/8
# Half-square weighted inverse-distance majorants reduce to beta moments.
r=S.Rational
B=lambda a,b:S.gamma(a)*S.gamma(b)/S.gamma(a+b)
assert B(2,r(3,2))/2==r(2,15) and B(2,r(1,2))/2==r(2,3)
assert S.simplify(B(r(3,2),r(5,2))/2-S.pi/32)==0
assert S.simplify(B(r(1,2),r(5,2))/2-3*S.pi/16)==0
print("inverse-distance half-square moments and all rational margins passed")

