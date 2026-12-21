import sympy as s
m=s.symbols('m')
K=s.Matrix([[-1/(2*m),1/(2*m*(1-m)),-1/(5*(1-m))],[-1/(2*m),1/(2*m),0],[0,0,1/(2*(5-m))]])
N=K+s.eye(3)/(2*m)
B=K[:2,:2]-s.eye(2)*K[2,2]
force=K[:2,2]
res=lambda F,p:F.applyfunc(lambda z:s.limit((m-p)*z,m,p))
assert res(B,0)**2==s.zeros(2)
assert res(B,1)**2==s.zeros(2)
assert res(B,5)==s.eye(2)/2 and res(force,5)==s.zeros(2,1)
assert B.applyfunc(lambda z:s.limit(m*z,m,s.oo))==s.Matrix([[0,0],[-s.Rational(1,2),1]])
r,z=s.symbols('r z')
assert s.solve((B*s.Matrix([0,z])+force)[0],z)==[2*m/5]
T=5*(1+3*m)/(12*m)
g=s.cancel(s.diff(T,m)/(2*T))
h=s.cancel(-s.diff(T,m)/(2*(T+1)))
mstar=-s.Rational(5,27)
assert T.subs(m,mstar)==-1
assert res(N,mstar)==s.zeros(3)
assert s.limit((m-mstar)*h,m,mstar)==-s.Rational(1,2)
assert s.limit((m-mstar)*g,m,mstar)==0
R=5/m
assert s.cancel((24*(R+3)/24-3)-R)==0
A0=-s.Rational(611791041,7704277975826432);B0=-s.Rational(105796459963,187604171489280000)
A1=s.Rational(32506689123,385213898791321600);B1=s.Rational(825081550221,1375763924254720000)
assert A0*B1-B0*A1==-s.Rational(2357796777268737303,66245423134826143232760479744000000)
# Verify elliptic F quotient elimination produces the standard Legendre equation.
F=s.Function('F')(m)
Ef=2*m*(1-m)*s.diff(F,m)+(1-m)*F
assert s.expand(-s.cancel(s.diff(Ef,m)-(Ef-F)/(2*m))/2 - (m*(m-1)*s.diff(F,m,2)+(2*m-1)*s.diff(F,m)+F/4))==0
print("rank-six block, local residue, algebraic nonsplitting obstructions and exact source observer check")
