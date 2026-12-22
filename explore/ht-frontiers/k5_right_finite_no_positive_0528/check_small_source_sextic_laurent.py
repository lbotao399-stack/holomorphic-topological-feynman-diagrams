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
    if n+p<=6 and j+h<=2:
     x=(n+p,k+b,l+c,j+h);z[x]=z.get(x,F(0))+a*v
  return P({k:v for k,v in z.items() if v})
 __rmul__=__mul__
 def __pow__(s,n):
  p=P(1)
  for j in range(n):p=p*s
  return p
 def __truediv__(s,t):return s*F(1,t)
def leg(n,direction,sg):
 return P({(n,direction*n,sg*direction*n,j):F(comb(n,j)*sg**j*2**n) for j in range(min(2,n)+1)})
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
def coeff(n,j,der=0):
 x=0;y=0
 for (p,k,l,q),v in A.a.items():
  if p!=n or k or q!=j:continue
  assert l%2==0
  k=(l//2+der)%4
  if k%2:y+=v*(1 if k==1 else -1)*(l if der else 1)
  else:x+=v*(1 if k==0 else -1)*(l if der else 1)
 assert y==0
 return F(x)
for n in (2,4,6):
 print("Laurent",n,coeff(n,0),coeff(n,0,1),coeff(n,2))
G,Gg,Gq=[-x/4 for x in (coeff(6,0),coeff(6,0,1),coeff(6,2))]
# u=sin² gamma has derivative 1 at pi/4. S0=(2+4u)+Q(6-4u).
C=F(70,33)*G/4
Cu=F(70,33)*(Gg-G)/4
Cq=F(70,33)*(Gq-G)/4
print("third normalized shell mode",C,Cu,Cq)
u,q=S.symbols('u q')
# First two modes are previous mass-matched B,A multiplied by S0.
B=(51240*q*q*u*u-63560*q*q*u+12915*q*q-102480*q*u*u+102480*q*u-34230*q+51240*u*u-38920*u+595)/(5184*(1+2*u+q*(3-2*u))**2)
A2=(27720*q*q*u*u-32200*q*q*u+2835*q*q-55440*q*u*u+55440*q*u-17430*q+27720*u*u-23240*u-1645)/(864*(1+2*u+q*(3-2*u))**2)
S0=2+4*u+q*(6-4*u);p={u:S.Rational(1,2),q:0}
row=lambda x:[2*x.subs(p),S.diff(x,u).subs(p),S.diff(x,q).subs(p)]
J=S.Matrix([row(B*S0),row(A2*S0),[4*C,Cu,Cq]])
print("unknown gain small-source normalized rank matrix",J,"det",S.factor(J.det()))

assert (coeff(4,0),coeff(4,0,1),coeff(4,2))==(F(181,4),F(-32),F(51,2))
assert (coeff(6,0),coeff(6,0,1),coeff(6,2))==(F(143),F(-3759,2),F(1129))
assert (C,Cu,Cq)==(F(-455,24),F(141575,528),F(-17255,132))
assert S.factor(J.det())==-S.Rational(275471875,769824)
print("PASS geometric sextic gives first third-mode unknown-gain shape rank")
