import sympy as s
from sympy.polys.rings import ring
from functools import lru_cache
r,Tau,bs=s.symbols('r tau b');K=s.QQ.frac_field(r,Tau,bs);R,y,E=ring('y,E',K)
rr=K.gens[0];sc=K.convert
a=K.one;b=K.gens[2];c=1/K.gens[1];P=1+sc((a+b)/(c-a))*rr;k0=sc((a+b)/2)*(1-rr)
def jet(i,j,sg):
 def mul(z,w):return R.from_dict({(a,b):h for (a,b),h in (z*w).items() if a<=i and b<=j})
 def bp(u,p):
  out=R.zero;z=R.one
  for n in range(i+j+1):
   out+=sc(s.binomial(p,n))*z;z=mul(z,u)
  return out
 kap=mul((b*(a+b)+a*y+E*y)*(1-rr)/(2*b),bp((y-E)/(2*b),-1))-k0
 q=s.Rational(-5,2) if sg=="C" else s.Rational(-3,2)
 F=mul(bp(-y*rr/(c-b),s.Rational(1,2)),bp((-E/(b-a)+E*y*rr/((b-a)*(c-a)))/P,s.Rational(1,2)))
 F=mul(F,bp((y-E)/(2*b),q))
 if sg=="C":F=mul(F,-(b*b-a*a+E*y)*(1-rr)**2/(2*b))
 else:F=-F/2
 out=[K.zero]*(i+j+2)
 for l in range(i+j+1):
  z=F.get((i,j),K.zero)/sc(s.factorial(l))
  if sg=="C":out[l]+=z
  else:out[l]+=(1+2*l)*z;out[l+1]+=2*k0*z
  F=mul(F,kap)
 return out
def coeffs(n):
 ts=[]
 for j,cf in [(n,-s.Rational(4*n*n+8*n+3,3)), (n+1,-(4+s.Rational(8,3)*n)*b*b*(n+1)), (n+2,-s.Rational(4,3)*b**4*(n+1)*(n+2))]:
  if j>0:ts.append((j-1,j,'C',cf))
 ts.append((n,n,'H',s.Rational(2,3)*b*b))
 if n>0:ts.append((n-1,n-1,'H',s.Rational(2,3)))
 V=[K.zero]*(2*n+5)
 for i,j,t,af in ts:
  for l,z in enumerate(jet(i,j,t)):V[l]+=sc(af)*z
 assert not V[-1]
 return [s.factor(x.as_expr()) for x in V[:-1]]






x,t=s.symbols('x t');V=[s.factor(v.subs(Tau,t/bs)) for v in coeffs(0)]
L=(bs+bs*t-(bs+1)*t*x)/(bs-t);P=x*(1-x)*L
from fractions import Fraction as F
from math import comb,factorial
q=(bs+1)*t/(bs*(1+t)); ps=[2,2,1,0]; ZZ=(F(7,5),F(1400001,10**6))
Qs=[s.Poly(s.cancel((1-t)*v.subs(r,1-x)*(2/(1+bs))**j*(1-q*x)**p),x) for j,(v,p) in enumerate(zip(V,ps))]


from math import comb,factorial
z,k=s.symbols('z k')
R=s.Rational
U=[]; Nnorm=0
for j,vv in enumerate(Qs):
 u=s.factor((96*(1-z)*z**2*vv.as_expr()).subs(bs,1/z))
 a,d=s.fraction(u);p=[2,2,1,0][j]
 assert s.expand(d-(1+t)**p)==0
 Nnorm+=sum(map(abs,s.Poly(a,x,z,t).coeffs()))
 pol=s.Poly(a,t)
 assert pol.degree()<=3+p
 U.append(s.Poly(s.expand(sum(c*k**i*(1-k)**(3+p-i) for (i,),c in pol.terms())),x,z,k))
assert Nnorm<15000
from math import lcm

U=[s.Poly(u.as_expr()*(1-(1+z)*k*x)**(2-[2,2,1,0][j]),x,z,k) for j,u in enumerate(U)]
for j,u in enumerate(U):
 raw=96*(1-z)*z**2*(1-t)*V[j].subs(r,1-x)*(2/(1+bs))**j*(1-q*x)**2
 direct=(1-k)**3*raw.subs(bs,1/z).subs(t,k/(1-k))
 assert s.cancel(direct-u.as_expr())==0
@lru_cache(None)
def transf(d,lo,hi):
 den=lcm(int(lo.q),int(hi.q))
 a,b=int(lo*den),int((hi-lo)*den)
 H=lcm(*(comb(d,i) for i in range(d+1)))
 pa=[a**i for i in range(d+1)];pb=[b**i for i in range(d+1)];pd=[den**i for i in range(d+1)]
 tmp=[[comb(i,j)*pa[i-j]*pb[j]*(H//comb(d,j)) for j in range(i+1)] for i in range(d+1)]
 B=[]
 for r in range(d+1):
  B.append([sum(tmp[i][j]*comb(r,j) for j in range(min(i,r)+1))*pd[d-i] for i in range(d+1)])
 return B,den**d*H










from fractions import Fraction as Q
from math import comb
qq,Ep=s.symbols('qq Ep')
qe=Q(162,215)
ratio=s.Rational(qe)
EtaPrime=(2*Ep-1-Ep**2/(1-qq))/(2*qq)
raw0=s.Poly(s.cancel((1+z)**5*U[0].as_expr().subs(k,qq/(1+z))),x)
mom=[Ep/(1-qq),(Ep/(1-qq)-1)/qq]
for j in range(raw0.degree()):
 mom.append(s.cancel(((1+j*(1+qq))*mom[-1]-s.Rational(2*j+1,2)*mom[-2])/(qq*s.Rational(2*j+1,2))))
F0=s.factor(s.cancel(sum(c*mom[i] for (i,),c in raw0.terms())))

m=s.symbols('m')

m,y=s.symbols('m y')
P=s.factor(s.cancel(F0.subs(Ep,1-qq*m)*3*qq/((1+z)**2*(1+z-qq)**2)))
def bez(expr,n):
 ex=s.Poly(expr,y)
 return [s.factor(sum(ex.nth(j)*s.binomial(k,j)/s.binomial(n,j) for j in range(k+1))) for k in range(n+1)]

U0=S0=s.cancel((1+z)**5*U[0].as_expr().subs(k,qq/(1+z)))
U1=s.cancel((1+z)**5*U[1].as_expr().subs(k,qq/(1+z)))
row=s.Poly(s.cancel((x*U0+U1)/2),x)
for j in range(len(mom)-2,row.degree()):
 mom.append(s.cancel(((1+j*(1+qq))*mom[-1]-s.Rational(2*j+1,2)*mom[-2])/(qq*s.Rational(2*j+1,2))))
F1=s.factor(s.cancel(sum(c*mom[i] for (i,),c in row.terms()).subs(Ep,1-qq*m)))
R=s.factor(s.cancel(F1*qq**2/((1+z)**2*(1+z-qq)**2)))

H=s.factor(s.cancel(R.subs(z,2*qq-1+2*(1-qq)*y)))

from fractions import Fraction as Q
from math import comb
Fh=s.factor(s.cancel(P.subs(z,2*qq-1+2*(1-qq)*y)/(4*(1-qq)**2)))
J=s.factor(s.cancel(H/(1-qq)**2))
K=s.factor(s.cancel(J-s.Rational(2,3)*Fh))
assert s.expand(K.subs(qq,1)-s.Rational(8,5)*(1-m)*(4*y-1))==0
U=s.factor(s.cancel((K-K.subs(qq,1))/(1-qq)))
T=s.factor(s.cancel((Fh.subs(y,s.Rational(1,4))-s.Rational(9,2)*(1-m))/(1-qq)))
assert U.is_polynomial(qq,y,m) and T.is_polynomial(qq,m)
def bern(expr,lo,hi):
 R=s.Poly(expr,qq,y,m);D=tuple(max(int(d),0) for d in R.degree_list())
 def tr(d,a,b):return [[sum(comb(k,j)*a**(k-j)*(b-a)**j*Q(comb(i,j),comb(d,j)) for j in range(min(i,k)+1)) for k in range(d+1)] for i in range(d+1)]
 A,B,C=[tr(d,l,h) for d,l,h in zip(D,lo,hi)]
 v=[sum(Q(c)*A[i][a]*B[j][b]*C[k][d] for (a,b,d),c in R.terms()) for i in range(D[0]+1) for j in range(D[1]+1) for k in range(D[2]+1)]
 return min(v),max(v)
lo,hi=(Q('.98'),Q(1,4),Q('.7')),(Q(1),Q('.4'),Q(1))
for poly in (U,T,-Fh.subs(y,s.Rational(2,5))):
 v=bern(poly,lo,hi);print('high-q exact Bernstein guard',list(map(float,v)),flush=True);assert v[0]>0
# physical m(.98) > .7, proven positive series.
a=Q(1);xv=Q('.98');D=M=Q(0)
for j in range(900):
 D+=a;M+=a*Q(2*j+1,2*j+2);a*=xv*Q(2*j+1,2*j+2)**2
assert M/(D+a/(1-xv))>Q('.7')
print('high-q late origin has strictly positive phase derivative uniformly .98≤q<1',flush=True)
