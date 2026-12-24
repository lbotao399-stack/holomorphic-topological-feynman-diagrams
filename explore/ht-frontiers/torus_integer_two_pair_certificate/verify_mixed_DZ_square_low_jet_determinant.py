import sympy as s
A,B=s.symbols('A B',real=True)
f2=[(9*A*A+6*A*B-15*B*B-19)*s.Rational(2,27),(9*A**3-9*A*A*B-9*A*B*B+33*A+9*B**3+9*B)*s.Rational(2,27)]
f3=[-(216*A**4-288*A**3*B-432*A*A*B*B+297*A*A+864*A*B**3-378*A*B-360*B**4+81*B*B+469)/108,
 -(216*A**5-648*A**4*B+432*A**3*B*B+297*A**3+432*A*A*B**3-873*A*A*B-648*A*B**4+855*A*B*B-311*A+216*B**5-279*B**3-527*B)/108]

dx,dy,m=s.symbols('dx dy m')
rp=216*A**5*dy-648*A**4*B*dy+(216*m-144)*A**4*dx+432*A**3*B**2*dy+(-288*m+576)*A**3*B*dx+(297*m*m+576*m)*A**3*dy+432*A*A*B**3*dy+(-432*m-864)*A*A*B*B*dx+(-873*m*m-1728*m)*A*A*B*dy+(297*m**3+378*m*m)*A*A*dx-648*A*B**4*dy+(864*m+576)*A*B**3*dx+(855*m*m+1728*m)*A*B*B*dy+(-378*m**3-756*m*m)*A*B*dx+(-311*m**4+216*m**3)*A*dy+216*B**5*dy+(-360*m-144)*B**4*dx+(-279*m*m-576*m)*B**3*dy+(81*m**3+378*m*m)*B*B*dx+(-527*m**4-216*m**3)*B*dy+(469*m**5+938*m**4)*dx
terms=s.Poly(rp,A,B,dx,dy,m).terms()


N,p,t,h,D,E=s.symbols('N p t h D E')
J=h*h+t*t-1
def red(f):
 a,b=s.fraction(s.cancel(f))
 return s.factor(s.cancel(s.rem(a,J,h)/s.rem(b,J,h)))
def f(n,j,A,B):
 return 15*j*A**3-(6*j+15*n)*A*A*B+(-9*j+6*n)*A*B*B+9*n*B**3+A*(19*j**3-10*j*j*n-61*j*n*n+52*n**3)+B*(33*j*j*n-42*j*n*n+9*n**3)
a=(t*p-N)/h;b=t/h
Dl=t*D+h*h*E;El=h*(-D+t*E)
alpha=p*Dl+a*El;beta=Dl+b*El
D2=2*(alpha*f(1,p,b,a)-beta*f(p,1,a,b))/(27*(1-p)**2*(a-b*p))
w=sum(v*a**i*b**k*Dl**u*El**v0*(p-1)**e for (i,k,u,v0,e),v in terms)
D3=-w/(108*(p-1)**4)

def Z(f):return red(N*D*f[0].subs({A:p/N,B:1/N},simultaneous=True)+N*E*f[1].subs({A:p/N,B:1/N},simultaneous=True))
S2=s.factor(s.cancel(D2.subs({t:0,h:1})+Z(f2)))
S3=s.factor(s.cancel(D3.subs({t:0,h:1})+Z(f3)))
det=s.factor(s.Matrix([S2,S3]).jacobian([D,E]).det())
print('square exact determinant',det)
F=(N*N+p*p-1)*(N*N+(p-1)**2)*(3*N**4-2*N*N*(p-1)**2+3*(p-1)**4)
assert s.factor(det-(-128*F/(243*N**3*(p-1)**4)))==0
