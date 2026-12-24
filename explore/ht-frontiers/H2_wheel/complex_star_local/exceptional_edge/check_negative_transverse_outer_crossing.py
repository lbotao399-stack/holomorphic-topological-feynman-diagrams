from math import comb
import sympy as S
I=S.I;u=S.symbols('u')
P=(1-u)*(-u+I)**4*((-19-7*I)*(-u)+7+19*I)/90090
poly=S.Poly(S.expand(P),u);H=1/S.sqrt(1-I)
out=0
for (j,),c in poly.terms():
 for k in range(7-j):
  n=2*j-4+2*k
  out+=c*2*(-I)**(j-7)*(-1)**k*comb(6-j,k)*H**(n+1)/(n+1)

assert S.simplify(out-8*(25-38*I)/(135135*S.sqrt(1-I)))==0
coef=S.exp(-9*I*S.pi/4)/2*(-S.Rational(4,9))*2**S.Rational(11,2)*2**S.Rational(5,2)*S.Rational(4,35)*out
target=-16384*2**(-S.Rational(1,4))*S.exp(-I*S.pi/8)*(25-38*I)/42567525
assert S.simplify(S.expand_complex(coef-target))==0
beta=lambda a,b:S.simplify(S.beta(a,b).rewrite(S.gamma))
assert beta(-S.Rational(7,2),2)==beta(S.Rational(5,2),2)==S.Rational(4,35)
assert beta(S.Rational(5,2),-S.Rational(7,2))==0
rho,v,e=S.symbols('rho v epsilon',real=True)
a=I+u;T=-e*a*(1+I*u);b=(T-a)/(1+a)
assert S.simplify(S.Matrix([a,b]).jacobian([u,e]).det()+a*(1+I*u)/(1+a))==0
assert S.simplify((T-(T-a)*e/(1+e))/e+I*a*u/(1+e))==0
assert S.simplify(S.diff(S.re(1+rho*(S.Symbol("t",real=True)/2+I*v)),rho).subs(S.Symbol("t",real=True),-1))==-S.Rational(1,2)
print("PASS: whole-angle matched crossing coefficient, equal Beta residues, and true transverse two-form geometry")
