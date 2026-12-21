import sympy as s
N,p,q,t,h,P,Q=s.symbols('N p q t h P Q')
J=h*h+t*t-1
def red(f):
 a,b=s.fraction(s.cancel(f))
 return s.factor(s.cancel(s.rem(a,J,h)/s.rem(b,J,h)))
def f(n,j,A,B):
 return 15*j*A**3-(6*j+15*n)*A*A*B+(-9*j+6*n)*A*B*B+9*n*B**3+A*(19*j**3-10*j*j*n-61*j*n*n+52*n**3)+B*(33*j*j*n-42*j*n*n+9*n**3)
S=(p+q-2*N*t)/(N*h);d=3*S/2
a=(t*p-N)/h;b=(t*q-N)/h
Dl=t*d+h;El=-h*d+t
alpha=p*Dl+a*El;beta=q*Dl+b*El
D2=2*(alpha*f(q,p,b,a)-beta*f(p,q,a,b))/(27*(q-p)**2*(a*q-b*p))
F=red((D2-40*N*S/9)*h**3)
F=s.factor(F.subs({p:(P+Q)/2,q:(P-Q)/2}))
G=s.factor(5*(P-2*N*t)**2-2*Q**2+4*N**2*(1-t*t))
print('F',F,flush=True);print('G',G,flush=True)
print('F on G (reduce Q²)',s.factor(s.rem(s.together(F).as_numer_denom()[0],G,Q)),flush=True)
A,B,dx,dy,m=s.symbols('A B dx dy m')
rp=216*A**5*dy-648*A**4*B*dy+(216*m-144)*A**4*dx+432*A**3*B**2*dy+(-288*m+576)*A**3*B*dx+(297*m*m+576*m)*A**3*dy+432*A*A*B**3*dy+(-432*m-864)*A*A*B*B*dx+(-873*m*m-1728*m)*A*A*B*dy+(297*m**3+378*m*m)*A*A*dx-648*A*B**4*dy+(864*m+576)*A*B**3*dx+(855*m*m+1728*m)*A*B*B*dy+(-378*m**3-756*m*m)*A*B*dx+(-311*m**4+216*m**3)*A*dy+216*B**5*dy+(-360*m-144)*B**4*dx+(-279*m*m-576*m)*B**3*dy+(81*m**3+378*m*m)*B*B*dx+(-527*m**4-216*m**3)*B*dy+(469*m**5+938*m**4)*dx
terms=s.Poly(rp,A,B,dx,dy,m).terms()

w=sum(v*a**i*b**k*Dl**u*El**v0*(p-q)**e*q**(5-i-k-e) for (i,k,u,v0,e),v in terms)
S3k=-193*N*S/27; S3l=-w/(108*(p-q)**4)
T=red((S3k+S3l)*h**5)
T=s.factor(T.subs({p:(P+Q)/2,q:(P-Q)/2}))
tn=s.fraction(T)[0]
tg=s.factor(s.rem(tn,G,Q))
print('T on G',tg,flush=True)
fn=s.factor(s.fraction(F)[0]/(-4*(t-1)*(t+1)))
r=s.symbols('r')
ft=s.factor(fn.subs(P,N*r)/N**2)
tt=s.factor(tg.subs(P,N*r)); print('F normalized',ft,'T normalized',tt,flush=True)

assert s.cancel(F+4*(t*t-1)*(-36*N*N*t+104*N*P*t*t-8*N*P-39*P*P*t)/(27*N))==0
expected=(t*t-1)**2*(-796*N*N*t+1560*N*P*t*t+8*N*P-585*P*P*t)
assert s.expand(tg-expected)==0
assert s.expand(expected/(t*t-1)**2/N**2).subs(P,N*r).simplify().expand()-15*ft==128*r-256*t or s.cancel(expected.subs(P,N*r)/(t*t-1)**2/N**2-15*ft-128*r+256*t)==0
print('mixed D/E: exact S2, G-reduced finite S3, and linear contradiction verified')
