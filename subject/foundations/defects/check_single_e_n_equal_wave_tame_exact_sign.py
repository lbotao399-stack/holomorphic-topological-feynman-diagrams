import sympy as S
from fractions import Fraction as F
s=S.symbols('s',positive=True)
l=S.Rational(3,2)-s
a=S.sqrt(s*(1-s))
assert S.simplify(S.integrate(l*a,(s,0,1))-S.pi/8)==0
e=((1+s)*S.log(1+s)+(1-s)*S.log(1-s))/2
assert S.simplify(S.integrate(l*e,(s,0,1))+S.Rational(2,3)-S.Rational(7,6)*S.log(2))==0
assert S.simplify(S.integrate(l*l*S.log((1+s)/(1-s)),(s,0,1))+S.Rational(8,3)-S.Rational(31,6)*S.log(2))==0
lnup=F(7,10); piup=F(22,7)
assert 2*sum(F(1,(2*i+1)*3**(2*i+1)) for i in range(4))>F(693,1000)
assert sum(F(1,k) for k in range(1,65))-6*F(693,1000)<F(3,5)
Jup=2*(piup*piup/16+F(8,15)*(-F(2,3)+F(7,6)*lnup)+F(4,15)*(-F(8,3)+F(31,6)*lnup))
Bup=F(16,15)*(lnup+F(3,5)-1)-F(196,225)
assert Jup<F(191,100) and Bup<-F(11,20)
assert -F(10,9)+F(2,3)*(Jup+Bup)<0
print('exact split moments and strict upper sign bound for full tame coefficient passed')

