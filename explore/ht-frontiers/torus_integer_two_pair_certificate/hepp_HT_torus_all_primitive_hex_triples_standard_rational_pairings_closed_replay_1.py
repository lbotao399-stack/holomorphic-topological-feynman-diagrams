import sympy as s
N,u=s.symbols('N u',integer=True)
h=s.sqrt(3)/2
def F(n,j,A,B):
 return 15*j*A**3-(6*j+15*n)*A*A*B+(-9*j+6*n)*A*B*B+9*n*B**3+A*(19*j**3-10*j*j*n-61*j*n*n+52*n**3)+B*(33*j*j*n-42*j*n*n+9*n**3)
def s2D(n,j,A,B):return s.cancel(2*F(n,j,A,B)/(27*(j-n)**2*(A*j-B*n)))
def s2O(n,j,A,B):
 a=A/n;b=B/n
 return s.cancel((-28+(a-b)**2+4*(a+b)*(a-b))/18)
def s2Z(A,B):return s.cancel(-2*(-15*A*A+6*A*B+9*B*B+9+52*A/B)/27)
aK=(u+N/s.Integer(2))/(N*h);bK=1/(N*h)
zk=s2Z(aK,bK)
aL=(-u/s.Integer(2)-N)/h;bL=-1/(2*h)
aV=(u-N)/(2*h);bV=1/(2*h)
ld=s2D(u,1,aL,bL); vd=s2D(N+u,1,aV,bV)

v=s.symbols('v',real=True)
P=s.cancel((zk+ld+vd)*27*N*N*(u-1)**2*(N+u-1)**2/4)

v=s.symbols('v',real=True)
P=s.cancel((zk+ld+vd)*27*N*N*(u-1)**2*(N+u-1)**2/4)
Q=141*N**6+123*N**4*v*v+144*N**4*v+51*N*N*v**4+96*N*N*v**3+5*v**6+16*v**5
assert s.cancel(32*P.subs(u,(v-N)/2+1)-Q)==0
y=s.symbols('y')
for vv in [-1,-2,-3]:
 assert all(c>=0 for c in s.Poly(s.expand(Q.subs({v:vv,N:y+1})),y).all_coeffs())
 assert Q.subs({v:vv,N:1})>0
ZOD=s.factor((zk+vd).subs(u,-1)+s2O(1,-1,-aL.subs(u,-1),-bL))
ZDO=s.factor((zk+ld).subs(u,-N-1)+s2O(1,-1,-aV.subs(u,-N-1),-bV))
f=[5,-26,94,-192,248,-160,64]
p0=s.Poly.from_list(f,N).as_expr()
assert s.cancel(ZOD-2*p0/(27*N*N*(N-2)**2))==0
assert s.cancel(ZDO-2*p0.subs(N,-N)/(27*N*N*(N+2)**2))==0
assert all(c>0 for c in s.Poly(s.expand(p0.subs(N,y+3)),y).all_coeffs())
assert all(c>0 for c in s.Poly(p0.subs(N,-N),N).all_coeffs())
print('all hex ZDD/ZOD/ZDO positive second coefficients verified')
