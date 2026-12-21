import pickle,sys,sympy as S
from math import factorial
from fractions import Fraction as F
from sympy.polys.rings import ring
from sympy.polys.domains import QQ_I as Z
RR,x,y,z=ring('x y z',Z);i=Z(0,1);b=-(1+i)/2
R=pickle.load(open(sys.argv[1],'rb'))
U=i*b*x*y+i*x*z+b*y*z
U1=i*b*x*y+b*y*z
V=-i-(1+i)*x/2+i*y+(1-i)*z/2
V1=U-i*b*x-(b+i*b)*y-b*z
def g(n):
 if n==0:return F(1)
 return (n-F(1,2))*g(n-1) if n>0 else g(n+1)/(n+F(1,2))
lead=RR.zero; nxt=RR.zero
for (I,J,K,L,M,N,p,q,r,s),c in R.items():
 E=2*(I+J+K+2*p+q)+min(2*(r+s),9)-27
 if E not in (4,6):continue
 assert r+s>=5 and E+(2*(r+s)-9)>6
 A=Z(F(factorial(5-r)*factorial(5-s))*g(r+s-5)/g(7))*c*(1+i)**(r-s)*i**(I+L)*b**(J+M)*x**I*y**J*z**K
 W=A*U**p*V**q
 if E==6:
  nxt+=W
 else:
  lead+=W
  d=F(9,2)-r-s;beta=-r-d+F((6-r)*(6-s))/(1+d)
  nxt+=W*(J+M-L*x-M*y-N*z-i*Z(beta))
  if p:nxt+=A*p*U**(p-1)*U1*V**q
  if q:nxt+=A*q*U**p*V**(q-1)*V1
assert not lead and len(nxt)==33
xx,yy,zz=map(S.Symbol,('x','y','z'))
from collections import Counter
counts=Counter()
for I,J,K,L,M,N,p,q,r,s in R:
 E=2*(I+J+K+2*p+q)+min(2*(r+s),9)-27
 if E in (4,6):counts[E,r+s]+=1
assert counts=={(4,7):60,(6,6):554,(6,7):60}
assert S.expand(nxt.as_expr().subs({xx:1,yy:1,zz:2}))==S.Rational(184,15015)+216*S.I/5005
assert S.expand(U.as_expr().subs({xx:1,yy:1,zz:2}))==(-1+S.I)/2
assert S.expand(V.as_expr().subs({xx:1,yy:1,zz:2}))==(1-3*S.I)/2
t,h,v=S.symbols("t h v")
poly=S.Poly(S.expand(nxt.as_expr().subs({xx:h*(1-t)/2,yy:1+h*v,zz:h*(1+t)/2})),h)
assert sorted(k[0] for k,c in poly.terms())==list(range(6,13))
want=(-S.Rational(19,90090)-S.I/12870)*(t+1)*(t+S.I)**4*(t-(133+156*S.I)/205)
assert S.expand(poly.nth(6)-want)==0
print("PASS: actual epsilon^2 cancellation, all epsilon^3 source rows, off-cut anchor and radial edge degree six")

w=v
tab=[
(6,90090,{(1,0): -19-7*S.I,(0,0):7+19*S.I}),
(7,180180,{(3,0):101-67*S.I,(2,1):-228-84*S.I,(2,0):-105+119*S.I,(1,1):168,(1,0):-113+39*S.I,(0,1):-228+84*S.I,(0,0):93-95*S.I}),
(8,180180,{(5,0):25+178*S.I,(4,1):505-335*S.I,(4,0):-239-126*S.I,(3,2):-570-210*S.I,(3,1):-190+1100*S.I,(3,0):-28-408*S.I,(2,2):630-570*S.I,(2,1):-1160-330*S.I,(2,0):408+200*S.I,(1,2):-570+630*S.I,(1,1):270-1040*S.I,(1,0):3+230*S.I,(0,2):-210-570*S.I,(0,1):475+465*S.I,(0,0):-169-74*S.I})]
for k,den,C in tab:
    expected=(t+1)*(t+S.I)**(10-k)*sum(c*t**n*w**m for (n,m),c in C.items())/den
    assert S.expand(poly.nth(k)-expected)==0
B0=-(t+S.I)/2
Q0=-(t+S.I)*w/2+S.I*(1-t*t)/4
p=S.Rational(11,2)
A6,A7,A8=[poly.nth(k) for k in (6,7,8)]
C7=A7-p*Q0/B0*A6
C8=A8-p*Q0/B0*A7+p*(p+1)/2*(Q0/B0)**2*A6
assert S.simplify(C8.subs({t:1,w:0}))==0
assert S.simplify(C8.subs({t:0,w:0}))==-S.Rational(95,576576)-191*S.I/2882880
assert S.simplify(C7.subs({t:1,w:0}))==S.Rational(4,6435)-4*S.I/9009
print("PASS: three exact overlap counterterm polynomials and nonzero logarithmic witness")

u,sw,h=S.symbols("u sw h")
polyw=S.Poly(S.expand(S.cancel(C8.subs({t:-u,w:S.Rational(1,2)-S.I*u/2-S.I*sw}),extension=S.I)),sw)
out=0
for (m,),pol in polyw.terms():
    assert m<=2
    z=S.Poly(pol,u)
    c=S.Rational(2*(-1)**m,1)/(1-(p-m))*2**(p-m-1)
    # t<0 with u>0: D=-u/2+i(v-1/2), B=(u-i)/2.
    # h²=u/(u-i), and each monomial maps to an even power of h.
    val=0
    for (j,),a in z.terms():
        d=j+m
        assert d<=8
        for k in range(9-d):
            n=2*d-8+2*k
            val+=a*2*(-S.I)**(d-9)*(-1)**k*S.binomial(8-d,k)*(1/S.sqrt(1-S.I))**(n+1)/(n+1)
    out+=c*2**p*val
out=S.simplify(out)
assert S.simplify(out-1024*(337915+4166*S.I)/(42567525*S.sqrt(1-S.I)))==0
assert S.simplify(S.expand_complex(out*S.exp(-9*S.I*S.pi/4)/2-512*2**(-S.Rational(1,4))*S.exp(-S.I*S.pi/8)*(337915+4166*S.I)/42567525))==0
print("PASS: nonzero complete two-normal common-X logarithmic coefficient per edge")

