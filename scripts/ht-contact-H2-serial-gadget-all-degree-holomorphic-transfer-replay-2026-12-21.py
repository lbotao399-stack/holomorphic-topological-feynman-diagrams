import sympy as S
from itertools import permutations
X1,X2,P1,P2,U1,U2,Y1,Y2,B1,B2,U,R,t1,t2 = S.symbols('X1 X2 P1 P2 U1 U2 Y1 Y2 B1 B2 U R t1 t2')
W1=X1+P1; W2=X2+P2
vars0=[(X1,X2,U1),(P1,P2,U2)]
Dcoef=[1,1,S.Rational(1,4)]
v=(B1,B2,U/2)
def D(P):
 ans=0
 for a,b,c in permutations(range(3)):
  s=(-1)**((a>b)+(a>c)+(b>c))
  ans+=s*v[c]*Dcoef[a]*Dcoef[b]*S.diff(P,vars0[0][a],vars0[1][b])
 return S.expand(ans)
def shape(g):
 out=0
 for (a,b),c in S.Poly(S.expand(g),t1,t2).terms():
  out+=c*S.gamma(a+S.Rational(1,2))*S.gamma(b+S.Rational(1,2))*S.sqrt(S.pi)/S.gamma(a+b+S.Rational(3,2))
 return S.factor(out)
def Transfer(f):
 P=U1*U2*(U-U1-U2)*f
 g=D(P).subs({X1:t1*Y1,X2:t1*Y2,P1:t2*Y1,P2:t2*Y2},simultaneous=True)
 L=(t1*(1-t1)*S.diff(g,U1,2)-2*t1*t2*S.diff(g,U1,U2)+t2*(1-t2)*S.diff(g,U2,2))/4
 mu={U1:t1*U,U2:t2*U}
 M0=shape(g.subs(mu,simultaneous=True))
 M1=shape(L.subs(mu,simultaneous=True))
 return S.cancel((-16*S.pi**23)*(M0/R**2+M1/R).subs(R,B1*Y1+B2*Y2+U**2))

w1,w2=S.symbols('w1 w2')
def Closed(f):
 T=S.diff(f,X1,w2)-S.diff(f,X2,w1)
 T=T.subs({X1:t1*Y1,X2:t1*Y2,w1:(t1+t2)*Y1,w2:(t1+t2)*Y2},simultaneous=True)
 return S.expand(4*S.pi**23*shape(t1*t2*(1-t1-t2)*T))
Fs=[S.Integer(1),X1,w1,X1*w1,X1*w2,X2*w1,X1*w1*w2]
for j in range(1,5):
 for k in range(1,5):
  Fs.extend([X1**j*w2**k,X2**j*w1**k])
Fs += [X1*X2*w1*w2, X1**2*X2*w1*w2, X1*w1**2*w2**2]
for f in Fs:
 got=Transfer(f.subs({w1:W1,w2:W2},simultaneous=True))
 want=Closed(f)
 assert S.cancel(got-want)==0,(f,got,want)
lead=Closed(X1*w1*w2)
assert lead==16*S.pi**24*Y1/315
assert S.cancel(128*S.pi**S.Rational(27,2)/15*lead/Y1)==2048*S.pi**S.Rational(75,2)/4725
assert (2*(7+12)+1,3*(5+8),7+12-(5+8))==(39,39,6)
assert Closed(X1*w2)==8*S.pi**24/105
assert Closed(X1*w2-X2*w1)==16*S.pi**24/105
print(len(Fs),'direct conditional Dirichlet checks passed; degree-nine linear output and degree-six-loop obstruction exact')
