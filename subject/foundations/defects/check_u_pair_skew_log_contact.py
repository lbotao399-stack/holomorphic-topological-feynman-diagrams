import sympy as S
r=S.Rational
P,Q,j,A,b,L,d=S.symbols('P Q j A b L d',positive=True)
SS=Q+j; beta=Q*j/SS; D=P*Q+j*(P+Q)
B=(-P*Q+j*(Q-P))/D**2; C=2*Q*(Q+j)/D**2
assert S.factor(B/D-(-1/(P+beta)**2+2*beta/(P+beta)**3)/SS**2)==0
assert S.factor(C/D-2*Q/(SS**2*(P+beta)**3))==0
Bf=lambda a,b:S.gamma(a)*S.gamma(b)/S.gamma(a+b)
assert S.simplify(Bf(r(3,2),r(1,2))-S.pi/2)==0
Lgamma=S.gamma(r(3,2))/(4*A*A)**r(3,2)
Hmass=S.pi**r(3,2)/(4*A); Ymass=S.sqrt(S.pi)
# signed e/Y are inserted afterward; check the positive magnitudes and the direct sign
sk=S.simplify((2*A/S.pi)*(S.pi/2)*(-4*A)*Lgamma*Hmass)
ev=S.simplify((2*A/S.pi)*(4*A*S.sqrt(S.pi))*Lgamma*Ymass*Hmass)
assert sk==-S.pi**2/(16*A*A) and ev==S.pi**2/(8*A*A)
x=S.symbols('x',positive=True); p=x*(1-x*x)*(x*x-r(3,7))
assert 2*S.integrate(x*p,(x,0,1))==0
assert 2*S.integrate(x*p*S.log(x),(x,0,1))==r(16,735)
assert S.simplify(4*sk*r(16,735)+4*S.pi**2/(735*A*A))==0
print('transverse inverse-conductance identities, distinct logarithmic/cusp factors and skew test moment passed')
