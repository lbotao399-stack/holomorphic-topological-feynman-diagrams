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
    if n+p<=8 and j+h<=8:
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
 return sum((term(n,1,sg)-term(n,-1,sg))/ (2*n) for n in range(1,9))
def fac(direction,sg,ex):
 a=F(1);Z=P(1)
 for n in range(1,9):
  a*=F(n-1-ex,n)
  Z=Z+a*term(n,direction,sg)
 return Z
ls=[P(0),ell(-1),ell(1)]
A=P(0)
for i in range(3):
 j,l=(i+1)%3,(i+2)%3
 X=ls[i]-(ls[j]+ls[l])/2;Y=ls[j]-ls[l]
 score=sum(sum(X**(2*k)*Y**(2*(n-k))*F(1,factorial(2*k)*factorial(2*(n-k))) for k in range(n+1))-(Y*F(3,2))**(2*n)*F(1,factorial(2*n)) for n in range(1,5))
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
T8=general(8)
E=S.factor(-S.Rational(35,78)*T8/S0)
print("T8",T8)

ss=1+2*u+q*(3-2*u)
C=S.factor(-S.Rational(35,66)*T6/S0)
x=S.symbols('x')
def numdet(Ps,ns):
 Ps=[S.cancel(p*ss) for p in Ps]
 rows=[[n*a,ss*S.diff(a,u)-a*S.diff(ss,u),ss*S.diff(a,q)-a*S.diff(ss,q)] for n,a in zip(ns,Ps)]
 a,b,c=rows[0];d,e,f=rows[1];g,h,i=rows[2]
 D=S.factor(S.Poly(a*(e*i-f*h)-b*(d*i-f*g)+c*(d*h-e*g),u,q).as_expr()/ss**5)
 return D
D6=numdet([B*S0,A2*S0,C],[2,2,4])
D8=numdet([B*S0,A2*S0,E],[2,2,6])
print("D8 exact polynomial degrees",S.Poly(S.fraction(D8)[0],u,q).degree_list(),flush=True)
P6=S.factor(-D6*96228*ss**4/(42875*(q-1)**2))
N8=S.fraction(D8)[0]
factors=S.factor_list(N8,u)[1]
print('D8 factored degrees',[(S.Poly(f,u,q).total_degree(),k) for f,k in factors],flush=True)
P8=S.Poly(N8,u).primitive()[1].as_expr()
Res=S.factor(S.resultant(P6,P8,u))

c,fs=S.factor_list(Res,q)
print("resultant factor (degree,multiplicity)",[(S.degree(a,q),k) for a,k in fs],flush=True)
R=[a for a,k in fs if S.degree(a,q)==18 and k==1][0]
assert all((a in fs or (-a[0],a[1]) in fs) for a in [(q-1,20),(q+1,2)])
assert len(fs)==3
RP=S.Poly(R,q)
assert [i for i in range(19) if RP.nth(i)<0]==[8,9,10]
assert all(RP.nth(i)>0 for i in range(19) if i not in (8,9,10))
assert RP.nth(0)>sum(-RP.nth(i)/S.Integer(5)**i for i in (8,9,10))
assert S.Rational('.38758')**2<S.Rational(1,5)
assert S.factor(D8.subs(q,0)-S.Rational(42875,14556672)*(35969002240*u**5-72397591424*u**4+62855187040*u**3-31320727600*u**2+6911381762*u-223841935)/(2*u+1)**4)==0
print("PASS octic determinant nonzero on entire physical leading sextic-zero curve")

