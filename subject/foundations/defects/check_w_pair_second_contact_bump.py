import sympy as S
x,c,L,d,A=S.symbols('x c L d A',positive=True)
r=S.Rational
B=lambda a,b:S.gamma(a)*S.gamma(b)/S.gamma(a+b)
assert B(r(1,2),r(3,2))+2*B(r(3,2),r(1,2))==3*S.pi/2
assert B(r(5,2),r(1,2))==3*S.pi/8
assert S.gamma(-r(3,2))==4*S.sqrt(S.pi)/3
psi=x*x*(1-x*x)*(x**4-r(10,11)*x*x+r(5,33))
assert [2*S.integrate(x**k*psi,(x,0,1)) for k in [0,1,2,3]]==[0,-r(1,1980),0,r(1,1980)]
m1=3/(8*A*A);m2=15/(64*A**4)
sums=[]
for sig in [1,-1]:
 z=A*(1-sig)
 v=-z*(16*A*A*m2-2*m1)-8*sig*A*m1-r(8,3)*m1*z
 assert S.simplify(v-(-4*z/A**2-3*sig/A))==0
 sums.append(v)
ratio=S.simplify((sums[0]-sums[1])/(-2*(-2*A)))
assert ratio==1/(2*A*A)
assert -2*r(1,24)*ratio/A==-1/(24*A**3)
print('exact Gamma–Beta cusp coefficients, null bump moments, far-support signed second-coefficient ratio passed')
