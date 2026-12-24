import sympy as s
A,B=s.symbols('A B',real=True)
f2=[(9*A*A+6*A*B-15*B*B-19)*s.Rational(2,27),(9*A**3-9*A*A*B-9*A*B*B+33*A+9*B**3+9*B)*s.Rational(2,27)]
f3=[-(216*A**4-288*A**3*B-432*A*A*B*B+297*A*A+864*A*B**3-378*A*B-360*B**4+81*B*B+469)/108,
 -(216*A**5-648*A**4*B+432*A**3*B*B+297*A**3+432*A*A*B**3-873*A*A*B-648*A*B**4+855*A*B*B-311*A+216*B**5-279*B**3-527*B)/108]

u=s.symbols('u')
J=B**2-A**2-1
P=1+(A+B)**2
S=A+B;p=1
f2e=f2[0]+f2[1]*S
f3e=f3[0]+f3[1]*S
target=2*P*(13+18/S**2+9/S**4)/27
for F in [f2e-2*(21*S*S-34-3/S**2)/27,f3e-s.Rational(15,8)*f2e-target]:
 assert s.rem(s.fraction(s.cancel(F))[0],J,B)==0

assert -2*(13*10+3*(81+s.Rational(1,9)))/27==-s.Rational(2240,81)
