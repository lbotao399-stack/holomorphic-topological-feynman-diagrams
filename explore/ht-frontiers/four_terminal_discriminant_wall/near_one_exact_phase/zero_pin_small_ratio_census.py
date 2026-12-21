import sympy as s
z,x,n,u,h=s.symbols('z x n u h')
a=[32*(z*z-1),64*(z*z-1),0,0]
b=[-75*z**4-44*z**3-34*z*z+20*z+85,-2*(z-1)*(15*z**3+29*z*z+45*z+31),4*(z-1)**2*(9*z*z+2*z-7),8*(z-1)**3*(z+1)]
F=s.Rational;lo=F(16,25);hi=F(5,7)
def bern(v,l,r):
 P=s.Poly(s.expand(v.subs(z,l+(r-l)*x)),x);d=P.degree()
 return [sum(P.nth(j)*s.binomial(i,j)/s.binomial(d,j) for j in range(i+1)) for i in range(d+1)]
mu=lambda i:s.binomial(2*i,i)/4**i
P=lambda i:4*(i+1)*(i+2)*(a[0]+i*a[1])+(2*i+1)*(2*i+3)*sum(b[j]*s.prod(i-k for k in range(j)) for j in range(4))
coef=[s.Poly(mu(i)*P(i)/(4*(i+1)**2*(i+2)),z) for i in range(113)]
for l,r,p,sg in [('0.76','0.82',4,1),('0.82','0.87',6,1),('0.87','0.91',9,1),('0.91','0.944',14,1),('0.944',F(29,30),23,1),(lo,hi,-5,-1)]:
 S=sum(coef[i]*F(p)**i/s.factorial(i) for i in range(113))
 assert min(bern(sg*S.as_expr(),F(l),F(r)))>10**7*F(abs(p))**110/(s.factorial(110)*(1-F(abs(p),111)))
for g,l,r in [(225*z**3-93*z*z-61*z+1,'.761','.762'),(75*z*z-56*z-3,'.796','.798'),(83*z**3-59*z*z-9*z-3,'.880','.881')]:
 assert min(bern(s.diff(g,z),lo,1))>0
 assert g.subs(z,F(l))<0<g.subs(z,F(r))
for c in [375*z**3-207*z**2+29*z-29,135*z**3+1757*z**2-1947*z+527]:
 assert min(bern(c,lo,1))>0
S0=-3*(z+1)**3*(7*z-5)/2
mm={n:u,n+1:u*(2*n+1)/(2*n+2)}
for i in range(2):
 j=n-i;mm[j-1]=mm[j]*2*j/(2*j-1)
def L(i,r):
 return 2*mm[r+1] if i==-1 else (1-mm[r+1]/(r+2))/(2*(r+1))
V=s.factor(sum((-1)**j*s.prod(n-k for k in range(j))*sum((-1)**k*s.binomial(j,k)*(a[j]*L(-1,n-j+k)+b[j]*L(1,n-j+k)) for k in range(j+1)) for j in range(4)))
assert s.cancel(V.subs(u,0)-S0/(n+1))==0
R=s.diff(V,u)
D=s.factor((n+2)*(2*n+1)/(2*n+2)*R.subs(n,n+1)-(n+1)*R)
def cert(v,l,r,sg):
 N,D=s.fraction(s.factor(v));assert D.subs({n:3,z:l})>0
 assert all(min(bern(sg*c,l,r))>0 for c in s.Poly(s.expand(N.subs(n,3+h)),h).all_coeffs())
cert(D,lo,hi,1)
cert(V.subs(u,F(5,16)),hi,1,-1)
assert min(bern(75*z**3+89*z*z-3*z-49,F(29,30),1))>0
assert sum(F(15)**j/s.factorial(j) for j in range(25))>10**6
print('exact boundary signs pass')
