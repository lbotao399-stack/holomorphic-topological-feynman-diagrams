import sympy as S
c,L,P,j,h,d,A,x,beta=S.symbols('c L P j h d A x beta',positive=True)
r=S.Rational
S0=P+j; Q=c+L; D=P*Q+j*(P+Q); La=L+beta
a=(P*Q+j*(Q-P))/D**2; b=-2*P*S0/D**2
assert S.factor((a/D-(1/(S0**2*(c+La)**2)-2*beta/(S0**2*(c+La)**3))).subs(beta,P*j/S0))==0
assert S.factor(((a-b)/D-(1/(S0**2*(c+La)**2)+2*(P-beta)/(S0**2*(c+La)**3))).subs(beta,P*j/S0))==0
assert S.simplify(S.gamma(r(3,2))*S.gamma(r(1,2)) -S.pi/2)==0
assert S.simplify(S.gamma(r(3,2))**2/S.gamma(3)-S.pi/8)==0
assert S.integrate((S.exp(-d*d*c)-1)/c**r(3,2),(c,0,S.oo))==-2*S.sqrt(S.pi)*d
co=2*A/S.pi*(-2*S.sqrt(S.pi))*2*A*S.gamma(r(3,2))/(4*A*A)**r(3,2)*(4/A)
assert S.simplify(co+2/A**2)==0
psi=x*x*(1-x*x)*(x*x-r(3,7))
assert 2*S.integrate(psi,(x,0,1))==0
assert 2*S.integrate(x*psi,(x,0,1))==r(1,84)
assert S.simplify(2*co*r(1,84)+1/(21*A*A))==0
print("Schwinger c-integral identities, Gamma cusp normalization and both bump moments passed")
