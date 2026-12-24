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




ep=s.symbols('ep')
AJ=[s.Poly(s.cancel(u.as_expr()/x**j).subs(k,(1-ep)/2),x,z,ep) for j,u in enumerate(U)]
RJ=[s.Poly(s.cancel((u.as_expr()-u.as_expr().subs(ep,0))/ep),x,z,ep) for u in AJ]

from itertools import product
def bcoef(poly,bb):
 p=s.Poly(poly,x,z,ep);dd=tuple(map(int,p.degree_list()))
 if p.is_zero:return F(0),F(0)
 terms=p.terms();d=lcm(*(int(v.q) for ind,v in terms));cs=[(i,j,k,int(v*d)) for (i,j,k),v in terms]
 ts,ds=zip(*(transf(m,s.Rational(l),s.Rational(r)) for m,(l,r) in zip(dd,bb)))
 vals=[sum(v*rx[i]*rz[j]*re[k] for i,j,k,v in cs) for rx in ts[0] for rz in ts[1] for re in ts[2]]
 de=d*ds[0]*ds[1]*ds[2]
 return F(min(vals),de),F(max(vals),de)
def falling(n,r):return factorial(n)//factorial(n-r) if r<=n else 0
for H in [5,6,7,8,9,10,12,14,16,18,20]:
 rows=[]
 for r in range(4):
  row=s.expand(sum(comb(j,r)*falling(H,j-r)*RJ[j].as_expr() for j in range(r,4)))
  lead=min(exp[0] for exp,c in s.Poly(row,x,z,ep).terms())
  row=s.cancel(row/x**lead)
  m=max(bcoef(row,((F(i,8),F(i+1,8)),(F(0),F(100,149)),(F(0),F(3,397))))[1] for i in range(8))
  rows.append(m)
 print(H,*map(float,rows),flush=True)
 if max(rows)<=0:
  print('high-order numerator pointwise nonpositive from n=',H,flush=True);break

assert H==8 and max(rows)<0
assert AJ[3].as_expr().subs(ep,0)==0

for rr in range(3):
 row=s.expand(sum(comb(j,rr)*falling(H,j-rr)*AJ[j].as_expr().subs(ep,0) for j in range(rr,4)))
 lead=min(exp[0] for exp,c in s.Poly(row,x,z,ep).terms())
 row=s.cancel(row/(x**lead*(1-x)))
 m=max(bcoef(row,((F(i,8),F(i+1,8)),(F(0),F(100,149)),(F(0),F(3,397))))[1] for i in range(8))
 assert m<0
 print('collision high moment row',rr,float(m),flush=True)
