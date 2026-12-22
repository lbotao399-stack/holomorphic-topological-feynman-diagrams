from fractions import Fraction as F
from math import comb,factorial
import sympy as S
# delta degree, theta Laurent frequency, gamma Laurent frequency, relative split degree
class P:
 def __init__(s,x=0):
  s.a=x.a.copy() if isinstance(x,P) else (x if isinstance(x,dict) else {(0,0,0,0):F(x)})
 def __add__(s,t):
  t=P(t);z=s.a.copy()
  for k,v in t.a.items():z[k]=z.get(k,F(0))+v
  return P({k:v for k,v in z.items() if v})
 __radd__=__add__
 def __neg__(s):return P({k:-v for k,v in s.a.items()})
 def __sub__(s,t):return s+-P(t)
 def __rsub__(s,t):return -s+t
 def __mul__(s,t):
  t=P(t);z={}
  for (n,k,l,j),a in s.a.items():
   for (p,b,c,h),v in t.a.items():
    if n+p<=6 and j+h<=6:
     x=(n+p,k+b,l+c,j+h);z[x]=z.get(x,F(0))+a*v
  return P({k:v for k,v in z.items() if v})
 __rmul__=__mul__
 def __pow__(s,n):
  p=P(1)
  for j in range(n):p=p*s
  return p
 def __truediv__(s,t):return s*F(1,t)
def leg(n,direction,sg):
 return P({(n,direction*n,sg*direction*n,j):F(comb(n,j)*sg**j*2**n) for j in range(n+1)})
# tip with 1+j has phi theta-gamma (sg_geometry=-1), so its radius exponent sign is opposite gamma sign.
def term(n,direction,sg):
 X=leg(n,direction,sg)
 return P({(p,k,l,j):v*(-1)**j for (p,k,l,j),v in X.a.items()})
def ell(sg):
 return sum((term(n,1,sg)-term(n,-1,sg))/ (2*n) for n in range(1,7))
def fac(direction,sg,ex):
 a=F(1);Z=P(1)
 for n in range(1,7):
  a*=F(n-1-ex,n)
  Z=Z+a*term(n,direction,sg)
 return Z
ls=[P(0),ell(-1),ell(1)]
A=P(0)
for i in range(3):
 j,l=(i+1)%3,(i+2)%3
 X=ls[i]-(ls[j]+ls[l])/2;Y=ls[j]-ls[l]
 score=sum(sum(X**(2*k)*Y**(2*(n-k))*F(1,factorial(2*k)*factorial(2*(n-k))) for k in range(n+1))-(Y*F(3,2))**(2*n)*F(1,factorial(2*n)) for n in range(1,4))
 for k,sg in ((1,-1),(2,1)):
  ex=F(-1) if i==k else F(-5,4)
  score=score*fac(1,sg,ex)*fac(-1,sg,ex)
 A=A+score

u,q=S.symbols('u q')
def general(n):
 out=0
 for (p,k,l,j),v in A.a.items():
  if p!=n or k:continue
  assert l%2==0 and j%2==0
  out+=S.Rational(v)*S.chebyshevt(abs(l)//2,1-2*u)*q**(j//2)
 return S.factor(out)
T2,T4,T6=map(general,(2,4,6))
print("L2",T2)
print("L4",T4)
print("L6",T6)
B=(51240*q*q*u*u-63560*q*q*u+12915*q*q-102480*q*u*u+102480*q*u-34230*q+51240*u*u-38920*u+595)/(5184*(1+2*u+q*(3-2*u))**2)
A2=(27720*q*q*u*u-32200*q*q*u+2835*q*q-55440*q*u*u+55440*q*u-17430*q+27720*u*u-23240*u-1645)/(864*(1+2*u+q*(3-2*u))**2)
S0=2+4*u+q*(6-4*u)
C=S.factor(-S.Rational(35,66)*T6/S0)

ss=1+2*u+q*(3-2*u)
Ps=[S.cancel(B*S0*ss),S.cancel(A2*S0*ss),S.cancel(C*ss)]
rows=[[n*x,ss*S.diff(x,u)-x*S.diff(ss,u),ss*S.diff(x,q)-x*S.diff(ss,q)] for n,x in zip((2,2,4),Ps)]
a,b,c=rows[0];d,e,f=rows[1];g,h,i=rows[2]
D=S.factor(S.Poly(a*(e*i-f*h)-b*(d*i-f*g)+c*(d*h-e*g),u,q).as_expr()/ss**5)
print("DET",D)
j,x,y,t=S.symbols('j x y t')
P=S.factor(-D*96228*ss**4/(42875*(q-1)**2))
R=S.cancel(P.subs(u,x/(1-q)))
print("R",S.Poly(R,x))
xmin=(1+2*j-3*j*j)/4
Pd=S.expand(S.diff(R,x).subs({q:j*j,x:xmin}, simultaneous=True))
Pdd=S.Poly(S.expand(S.diff(R,x,2).subs({q:j*j,x:xmin+y},simultaneous=True)),y)
print("Pdmin",S.factor(Pd))
print("Pdd coefficients",[(a,S.factor(b)) for a,b in Pdd.terms()])
for name,F in [('dd0',Pdd.nth(0)),('dd1',Pdd.nth(1)),('dmin_above1/10',Pd)]:
 jj=(S.Rational(1,10)+t)/(1+t) if name[0]=='d' and 'above' in name else t/(1+t)
 G=S.cancel(F.subs(j,jj));n,d=S.fraction(G)
 Cc=S.Poly(n,t).all_coeffs()
 print(name,"neg",[a for a in Cc if a<0],"coeffs",Cc)
Pmin=S.cancel(R.subs({q:j*j,x:xmin},simultaneous=True))
g=S.cancel(Pmin.subs(j,t/(1+t)));n,d=S.fraction(g)
print("Pmin transformed",S.Poly(n,t).all_coeffs())
top=S.cancel(R.subs({q:j*j,x:1-j*j},simultaneous=True).subs(j,t/(1+t)));n,d=S.fraction(top)
print("top coeff",S.Poly(n,t).all_coeffs())

def projective(P,j,a):
 P=S.Poly(P,j);return [S.Poly(S.expand(sum(b*(a+t)**k*(1+t)**(P.degree()-k) for (k,),b in P.terms())),t).nth(i) for i in range(P.degree()+1)]
assert all(v>0 for v in projective(Pdd.nth(0),j,0))
assert S.factor(Pdd.nth(0)-(4026075*j**4-4498608*j**3+28682074*j*j-4498608*j+4026075))==0
assert S.Rational(4026075)-S.Rational(4498608**2,4*24183466)-S.Rational(8997216**2,4*52483056)>0
assert S.factor(Pdd.nth(1)+8997216-48*j*(1093397-187442*j))==0
assert all(v>0 for v in projective(Pd,j,S.Rational(1,10)))
assert all(v>0 for v in projective(S.expand(R.subs({q:j*j,x:1-j*j},simultaneous=True)),j,0))
signs=[S.sign(x) for x in projective(Pmin,j,0) if x]
assert signs==[-1]*4+[1]*5
assert Pmin.subs(j,S.Rational('.38757'))<0<Pmin.subs(j,S.Rational('.38758'))
P0=P.subs(q,0)
assert P0.subs(u,S.Rational('.48635'))<0<P0.subs(u,S.Rational('.48637'))
assert P.subs(q,1)==2522880
assert S.factor(D.subs({u:S.Rational(1,2),q:0}))==-S.Rational(275471875,769824)
print("PASS exact full leading sextic rank-zero locus in strict unique-apex template domain")
