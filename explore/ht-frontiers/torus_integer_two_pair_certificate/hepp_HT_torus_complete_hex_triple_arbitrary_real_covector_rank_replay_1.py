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

v=s.symbols('v',integer=True)
A0=(u+N/2)/h; B0=(v+N/2)/h
S=(A0+B0)/N;Dx=3*S/2
ax=N*Dx+A0;bx=N*Dx+B0
def val(f):return s.factor(f.subs({alpha:ax,beta:bx},simultaneous=True))
fk=-40*N*S/9
ld=s2D(u,v,(-u/2-N)/h,(-v/2-N)/h)
vd=s2D(N+u,N+v,(u-N)/(2*h),(v-N)/(2*h))
target=-16*N*S/9
assert s.cancel(val(ld+vd)+fk-target)==0
# This frame sets the zero first at l, so swap computational pairings.
def sw(X):return X.subs({alpha:beta,beta:alpha},simultaneous=True)
zl=sw(s2Z((-v/2-N)/(v*h),-N/(v*h)))
# u=0 by zero assumption; v can have either sign (orient label but retain covector pairings).
assert s.cancel((val(zl+vd)+fk-target).subs(u,0))==0
# O at l. u>0 after exchanging sources if needed.
ol=s2O(u,-u,(-u/2-N)/h,(u/2-N)/h)
assert s.cancel((val(ol+vd)+fk-target).subs(v,-u))==0
# Third axis Z special u=N,v=-N; normalize active first.
zv=s2Z(0,-1/(2*h))
assert s.cancel((val(ol+zv)+fk-target).subs({u:N,v:-N},simultaneous=True))==0
print('arbitrary-covector E-containing shell S2 identity across D, Z, O checked')
