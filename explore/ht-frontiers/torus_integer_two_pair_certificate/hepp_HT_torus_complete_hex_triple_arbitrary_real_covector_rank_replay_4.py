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
A,B,dx,dy,m=s.symbols('A B dx dy m')
rp=216*A**5*dy-648*A**4*B*dy+(216*m-144)*A**4*dx+432*A**3*B**2*dy+(-288*m+576)*A**3*B*dx+(297*m*m+576*m)*A**3*dy+432*A*A*B**3*dy+(-432*m-864)*A*A*B*B*dx+(-873*m*m-1728*m)*A*A*B*dy+(297*m**3+378*m*m)*A*A*dx-648*A*B**4*dy+(864*m+576)*A*B**3*dx+(855*m*m+1728*m)*A*B*B*dy+(-378*m**3-756*m*m)*A*B*dx+(-311*m**4+216*m**3)*A*dy+216*B**5*dy+(-360*m-144)*B**4*dx+(-279*m*m-576*m)*B**3*dy+(81*m**3+378*m*m)*B*B*dx+(-527*m**4-216*m**3)*B*dy+(469*m**5+938*m**4)*dx
terms=s.Poly(rp,A,B,dx,dy,m).terms()



def s3D(n,j,A,B):
 det=n*B-j*A
 D=(alpha*B-beta*A)/det;E=(n*beta-j*alpha)/det
 y=sum(c*A**i*B**k*D**u*E**v*(n-j)**e*j**(5-i-k-e) for (i,k,u,v,e),c in terms)
 return s.cancel(-y/(108*(n-j)**4))

def s2Z(A,B):
 return 2*(alpha*(9*A*A+6*A*B-15*B*B-19)+beta*(-15*A*A+6*A*B+9*B*B+9+52*A/B))/27
def s3Z(A,B):
 D=alpha-A*beta/B;E=beta/B
 Dstar=216*A**4-288*A**3*B-432*A*A*B*B+297*A*A+864*A*B**3-378*A*B-360*B**4+81*B*B+469
 Estar=216*A**5-648*A**4*B+432*A**3*B*B+297*A**3+432*A*A*B**3-873*A*A*B-648*A*B**4+855*A*B*B-311*A+216*B**5-279*B**3-527*B
 return -(Dstar*D+Estar*E)/108
def s3O(A,B):
 S=A+B;T=A-B;E=(alpha+beta)/S;D=(alpha-beta-T*E)/2
 return s.cancel(-S*(144*D*T**3+216*D*T+54*E*T**4+9*E*T*T-1676*E)/432)
aK=(u+N/s.Integer(2))/(N*h);bK=1/(N*h)
aL=(-u/s.Integer(2)-N)/h;bL=-1/(2*h)
aV=(u-N)/(2*h);bV=1/(2*h)
zk=[s2Z(aK,bK),s3Z(aK,bK)]
ld=[s2D(u,1,aL,bL),s3D(u,1,aL,bL)]
vd=[s2D(N+u,1,aV,bV),s3D(N+u,1,aV,bV)]
def det(rows):return s.factor(s.Matrix(rows).jacobian([alpha,beta]).det())

lo=[s2O(1,-1,-aL.subs(u,-1),-bL),s3O(-aL.subs(u,-1),-bL)]
vo=[s2O(1,-1,-aV.subs(u,-N-1),-bV),s3O(-aV.subs(u,-N-1),-bV)]
ZZ=([(x+y).subs(u,-1)+z for x,y,z in zip(zk,vd,lo)],[(x+y).subs(u,-N-1)+z for x,y,z in zip(zk,ld,vo)])
for tag,rr in zip(['ZOD','ZDO'],ZZ):
 rows=[s.factor(s.cancel(q)) for q in rr]

 e=-1 if tag=='ZOD' else 1
 L=N+e
 H=L**6-9*L**4+63*L*L+9
 expected=-64*L*(L*L+3)**2*H/(243*N**3*(N+2*e)**4)
 assert s.cancel(s.Matrix(rows).jacobian([alpha,beta]).det()-expected)==0
print('ZOD/ZDO exact rank determinants verified')
