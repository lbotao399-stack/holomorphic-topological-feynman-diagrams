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

x,y,u,v=s.symbols('x y u v',real=True)
nm=(x+u)/2;jm=(-x+u)/2;pm=(y+v)/2;qm=(-y+v)/2
Ht=s.Rational(3,4); o=s.Rational(1,2)
frames=[
 (nm,jm,pm+o*nm,qm+o*jm,D,E,x),
 (pm,qm,-o*pm-nm,-o*qm-jm,-o*D+Ht*E,-D-o*E,y),
 (nm+pm,jm+qm,o*(pm-nm),o*(qm-jm),o*D+Ht*E,-D+o*E,x+y)]
R2=0;R3=0
for n0,j0,a,b,d,e,k in frames:
 h2,h3=rows(n0,j0,a,b,d,e,Ht)
 prod=s.prod(k0 for k0 in [x,y,x+y] if k0!=k)
 R2+=prod**2*h2
 R3+=prod**4*h3
r2=[s.factor(s.diff(R2,i)) for i in [D,E]]
r3=[s.factor(s.diff(R3,i)) for i in [D,E]]
print('rows factors',[[ (s.total_degree(z0),e,len(s.Poly(z0,x,y,u,v).terms())) for z0,e in s.factor_list(f)[1]] for f in r2+r3],flush=True)
T=s.factor(r2[0]*r3[1]-r2[1]*r3[0])

R0=x*x+x*y+y*y
H=2*R0**3-9*x*x*y*y*(x+y)**2
expect=324*x*x*y*y*(x+y)**2*(-u*y+v*x)**2*R0**2*(2*u*x+u*y+v*x+2*v*y)*H
assert s.factor(T-expect)==0
assert s.factor(4*R0**3-27*x*x*y*y*(x+y)**2-(x-y)**2*(2*x+y)**2*(x+2*y)**2)==0
print('unequal-norm hex DDD exact two-row determinant and positive sextic verified')
