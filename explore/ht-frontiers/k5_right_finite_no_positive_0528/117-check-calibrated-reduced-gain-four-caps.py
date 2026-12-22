import sympy as S
u,q,z,v=S.symbols("u q z v")
S0=2+4*u+q*(6-4*u);ss=S0/2
B=(51240*q*q*u*u-63560*q*q*u+12915*q*q-102480*q*u*u+102480*q*u-34230*q+51240*u*u-38920*u+595)/(5184*ss**2)
A=(27720*q*q*u*u-32200*q*q*u+2835*q*q-55440*q*u*u+55440*q*u-17430*q+27720*u*u-23240*u-1645)/(864*ss**2)
B0,A0=S0*B,S0*A
rows=S.Matrix([[2*f,S.diff(f,u),S.diff(f,q)] for f in (B0,A0,S0)])
D=S.factor(rows.subs(q,S.Rational(1,4)).det())
assert S.cancel(D-6125*(546*u-43)/(108*(6*u+7)**2))==0
lo,hi=S.Rational('.316'),S.Rational('.318')
a=6125*(546*lo-43)/(108*(6*hi+7)**2)
b=6125*(546*hi-43)/(108*(6*lo+7)**2)
print("calibrated center determinant bracket",float(a),float(b))
assert 92<a<b<94
U0=(35*z-21*z**5+10*z**7)/24
g=z*(1-z*z)**3
y=[S.cancel(S.diff(f,z)/(1-z*z)**2) for f in (U0,g,g*z*z)]
assert y==[S.Rational(35,24)*(1+2*z*z),1-7*z*z,3*z*z-9*z**4]
P=S.Matrix([[S.Poly(f,z).coeff_monomial(z**k) for k in (0,2,4)] for f in y])
assert P.det()!=0
print("PASS exact known-reduced-gain determinant and any-four evaluation basis")

a,b=S.Rational('.316'),S.Rational('.318')
P=lambda u:1428*u*u+2725*u-462
low=96*(546*a-43)/(P(b)*(6*b+7))
high=96*(546*b-43)/(P(a)*(6*a+7))
assert S.Rational('2.54')<low<high<S.Rational('2.61')
print("calibration log-tangent guard",float(low),float(high))

V=rows.row(0).cross(rows.row(1))
assert S.factor((rows.row(2).dot(V)/(S0*V[2])).subs(q,S.Rational(1,4))-96*(546*u-43)/((6*u+7)*(1428*u*u+2725*u-462)))==0
print("PASS independently identified log-scale derivative along the rank-two fiber")
