import sympy as s
A,B=s.symbols('A B')
dx,dy,m=s.symbols('dx dy m')
rp=216*A**5*dy-648*A**4*B*dy+(216*m-144)*A**4*dx+432*A**3*B**2*dy+(-288*m+576)*A**3*B*dx+(297*m*m+576*m)*A**3*dy+432*A*A*B**3*dy+(-432*m-864)*A*A*B*B*dx+(-873*m*m-1728*m)*A*A*B*dy+(297*m**3+378*m*m)*A*A*dx-648*A*B**4*dy+(864*m+576)*A*B**3*dx+(855*m*m+1728*m)*A*B*B*dy+(-378*m**3-756*m*m)*A*B*dx+(-311*m**4+216*m**3)*A*dy+216*B**5*dy+(-360*m-144)*B**4*dx+(-279*m*m-576*m)*B**3*dy+(81*m**3+378*m*m)*B*B*dx+(-527*m**4-216*m**3)*B*dy+(469*m**5+938*m**4)*dx
terms=s.Poly(rp,A,B,dx,dy,m).terms()

n,j,p,q,t,H,D,E=s.symbols('n j p q t H D E')
def f(n,j,A,B,H):
 return 15*j*A**3-(6*j+15*n)*A*A*B+(-9*j+6*n)*A*B*B+9*n*B**3+H*(A*(19*j**3-10*j*j*n-61*j*n*n+52*n**3)+B*(33*j*j*n-42*j*n*n+9*n**3))
def rows(n,j,a,b,d,e,H):
 x=n*d+a*e; y=j*d+b*e
 g2=2*(x*f(j,n,b,a,H)-y*f(n,j,a,b,H))
 g3=-sum(c*a**i*b**k*d**u*e**v*(n-j)**w*j**(5-i-k-w)*H**(2+(v-i-k)//2) for (i,k,u,v,w),c in terms)
 return g2,g3

x,y,u=s.symbols('x y u',real=True)
mp={n:(x-y*u)/2,j:(-x-y*u)/2,p:(y+x*u)/2,q:(-y+x*u)/2}
def base(n0,j0,a,b,d,e):
 R=rows(n0,j0,A,B,dx,dy,1)
 return [v.subs({A:a,B:b,dx:d,dy:e},simultaneous=True) for v in R]
NN,JJ,PP,QQ=[mp[v] for v in [n,j,p,q]]
def frame(n0,j0,a,b,d,e,da,db,dd,de):
 rr=rows(n0,j0,A,B,dx,dy,1)
 ps={A:a,B:b,dx:d,dy:e}
 get=lambda f:s.Poly(f.subs(ps,simultaneous=True),x,y,u,D,E)
 R=[get(v) for v in rr]
 T=[get(da*s.diff(v,A)+db*s.diff(v,B)+dd*s.diff(v,dx)+de*s.diff(v,dy)) for v in rr]
 return R,T
F,L=frame(NN,JJ,PP,QQ,D,E,-NN,-JJ,0,0)
M,R=frame(PP,QQ,-NN,-JJ,E,-D,PP,QQ,D,E)
A2=(y*y*F[0]+x*x*M[0]).as_expr();A3=(y**4*F[1]+x**4*M[1]).as_expr()
B2=(y*y*L[0]+x*x*R[0]).as_expr();B3=(y**4*L[1]+x**4*R[1]).as_expr()
zz=lambda a,b:s.diff(a,D)*s.diff(b,E)-s.diff(a,E)*s.diff(b,D)
assert s.factor(zz(A2,A3))==0
expected=32*u**3*x*x*y*y*(x*x-y*y)*(x*x+y*y)*(81*x**8+186*x**6*y*y+314*x**4*y**4+186*x*x*y**6+81*y**8)
assert s.factor(zz(A2,B3)+zz(B2,A3)-expected)==0
F,_=frame(n,j,p,q,D,E,0,0,0,0)
M,_=frame(p,q,-n,-j,E,-D,0,0,0,0)
a=n-j;b=p-q;delta=j*p-n*q
S2=(b*b*F[0]+a*a*M[0]).as_expr()
S3=(b**4*F[1]+a**4*M[1]).as_expr()
target=1536*a*a*b*b*delta**2*(n*n+p*p-j*j-q*q)*(a*a+b*b)*(3*a**4-2*a*a*b*b+3*b**4)
assert s.factor(zz(S2,S3)-target)==0
print('D/D exact square determinant and first derivative on square-equal norm locus verified')
