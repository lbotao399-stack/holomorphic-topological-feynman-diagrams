import sympy as s
A,B=s.symbols('A B',real=True)
f2=[(9*A*A+6*A*B-15*B*B-19)*s.Rational(2,27),(9*A**3-9*A*A*B-9*A*B*B+33*A+9*B**3+9*B)*s.Rational(2,27)]
f3=[-(216*A**4-288*A**3*B-432*A*A*B*B+297*A*A+864*A*B**3-378*A*B-360*B**4+81*B*B+469)/108,
 -(216*A**5-648*A**4*B+432*A**3*B*B+297*A**3+432*A*A*B**3-873*A*A*B-648*A*B**4+855*A*B*B-311*A+216*B**5-279*B**3-527*B)/108]


m,t,H=s.symbols('m t H',real=True)
S=(m-2*t)/H; Dl=m*(t*(3*S/2)+H);El=m*(-H*(3*S/2)+t)
a=(t*m-1)/(m*H);b=-1/(m*H)
Y=s.cancel((f2[0].subs({A:a,B:b},simultaneous=True)*Dl+f2[1].subs({A:a,B:b},simultaneous=True)*El-40*S/9)*H**3)
F=-39*m*m*t+104*m*t*t-8*m-36*t
assert s.rem(s.fraction(s.cancel(Y-4*(1-t*t)*F/27))[0],H*H+t*t-1,H)==0
G=18*m*m-120*m*t+96*t*t+24
A0=-t/H;B0=(m-t)/H
assert s.rem(s.expand((18*A0*A0+84*A0*B0+18*B0*B0+24)*H*H-G),H*H+t*t-1,H)==0
J=B*B-A*A-1;Sv=A+B;T=A-B;P=1+Sv*Sv
tests=[f2[0]+f2[1]*T+s.Rational(104,27),f3[0]+f3[1]*T+s.Rational(65,9),
 f3[0]+f3[1]*Sv-s.Rational(15,8)*(f2[0]+f2[1]*Sv)-2*P*(13+18/Sv**2+9/Sv**4)/27]
assert all(s.rem(s.fraction(s.cancel(f))[0],J,B)==0 for f in tests)
print('mixed E/Z S2, S3 phase coefficient, and zero-label equal-norm identities checked')
