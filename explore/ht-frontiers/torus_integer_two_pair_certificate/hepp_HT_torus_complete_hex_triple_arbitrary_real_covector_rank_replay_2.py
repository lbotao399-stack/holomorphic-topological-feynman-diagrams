import sympy as s
N,u=s.symbols('N u',integer=True)
h=s.sqrt(3)/2
def F(n,j,A,B):
 return 15*j*A**3-(6*j+15*n)*A*A*B+(-9*j+6*n)*A*B*B+9*n*B**3+A*(19*j**3-10*j*j*n-61*j*n*n+52*n**3)+B*(33*j*j*n-42*j*n*n+9*n**3)

alpha,beta=s.symbols('alpha beta',real=True)
def s2D(n,j,A,B):return s.cancel(2*(alpha*F(j,n,B,A)-beta*F(n,j,A,B))/(27*(j-n)**2*(A*j-B*n)))
def s2O(n,j,A,B):
 S=(A+B)/n;T=(A-B)/n
 return s.cancel(((alpha+beta)*(28-T*T)+4*(alpha-beta)*S*T)/18)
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
 D=(alpha*B-beta*A)/det;E=(n*beta-j*alpha)/det
 y=sum(c*A**i*B**k*D**u*E**v*(n-j)**e*j**(5-i-k-e) for (i,k,u,v,e),c in terms)
 return s.cancel(-y/(108*(n-j)**4))
def s3O(A,B):
 S=A+B;T=A-B;E=(alpha+beta)/S;D=(alpha-beta-T*E)/2
 return s.cancel(-S*(144*D*T**3+216*D*T+54*E*T**4+9*E*T*T-1676*E)/432)
vv=s.factor(s3O(aK,bK)+s3D(u,v,aL,bL)+s3D(N+u,v-N,aV,bV))
def shift(x):return s.factor(s.cancel(x.subs({u:(P+W-N)/2,v:(P-W+N)/2},simultaneous=True)))
f,g=shift(S),shift(vv)
M=s.Matrix([f,g]).jacobian([alpha,beta])
H=9*N**6+63*N**4*W**2-9*N*N*W**4+W**6
expected=-64*P*W*(3*N*N+W*W)**2*H/(243*N**4*(N-W)**4*(N+W)**4)
assert s.cancel(M.det()-expected)==0
print('ODD exact rank determinant verified')
