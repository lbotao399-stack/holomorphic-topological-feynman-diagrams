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

v,P,W=s.symbols('v P W',integer=True)
aK=(u+N/s.Integer(2))/(N*h);bK=(v-N/s.Integer(2))/(N*h)
ok=s2O(1,-1,aK,bK)
aL=(-u/s.Integer(2)-N)/h;bL=(-v/s.Integer(2)+N)/h
aV=(u-N)/(2*h);bV=(v+N)/(2*h)
ld=s2D(u,v,aL,bL);vd=s2D(N+u,v-N,aV,bV)
S=s.factor(ok+ld+vd)
A,B,dx,dy,m=s.symbols('A B dx dy m')
rp=216*A**5*dy-648*A**4*B*dy+(216*m-144)*A**4*dx+432*A**3*B**2*dy+(-288*m+576)*A**3*B*dx+(297*m*m+576*m)*A**3*dy+432*A*A*B**3*dy+(-432*m-864)*A*A*B*B*dx+(-873*m*m-1728*m)*A*A*B*dy+(297*m**3+378*m*m)*A*A*dx-648*A*B**4*dy+(864*m+576)*A*B**3*dx+(855*m*m+1728*m)*A*B*B*dy+(-378*m**3-756*m*m)*A*B*dx+(-311*m**4+216*m**3)*A*dy+216*B**5*dy+(-360*m-144)*B**4*dx+(-279*m*m-576*m)*B**3*dy+(81*m**3+378*m*m)*B*B*dx+(-527*m**4-216*m**3)*B*dy+(469*m**5+938*m**4)*dx
terms=s.Poly(rp,A,B,dx,dy,m).terms()


def s3D(n,j,A,B):
 det=n*B-j*A
 D=A/det;E=-n/det
 y=sum(c*A**i*B**k*D**u*E**v*(n-j)**e*j**(5-i-k-e) for (i,k,u,v,e),c in terms)
 return s.cancel(-y/(108*(n-j)**4))
def s3O(A,B):
 S=A+B;T=A-B;D=A/S;E=-1/S
 return s.cancel(-S*(144*D*T**3+216*D*T+54*E*T**4+9*E*T*T-1676*E)/432)
vv=s.factor(s3O(aK,bK)+s3D(u,v,aL,bL)+s3D(N+u,v-N,aV,bV))
# P and W now distinct symbols; the imported monomial hash uses rp.
T3=s.factor(s.cancel(vv.subs({u:(P+W-N)/2,v:(P-W+N)/2},simultaneous=True)))
big=33*N**6+15*N**4*W**2+15*N**2*W**4+W**6
r=s.factor(s.cancel(T3.subs(P,-big/(4*W*(W*W+3*N*N)**2))))

R2=s.factor(s.cancel(S.subs({u:(P+W-N)/2,v:(P-W+N)/2},simultaneous=True)))
assert s.cancel(R2-2*(big+4*P*W*(W*W+3*N*N)**2)/(27*N*N*(N-W)**2*(N+W)**2))==0
assert s.cancel(r-4*(9*N**6+63*N**4*W**2-9*N*N*W**4+W**6)/(9*N*N*(N-W)**2*(N+W)**2))==0
x=s.symbols('x')
assert s.expand(x**3-9*x*x+63*x+9-(x*((x-s.Rational(9,2))**2+s.Rational(171,4))+9))==0
print('hex ODD exact third coefficient on second-jet tune verified')
