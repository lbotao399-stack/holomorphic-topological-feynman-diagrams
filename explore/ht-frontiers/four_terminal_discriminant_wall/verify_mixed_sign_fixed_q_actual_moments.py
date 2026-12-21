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
from math import comb,factorial
from collections import defaultdict
from functools import lru_cache
q0=Q(162,215); N=105
degk=max(u.degree(k) for u in U)
polys=[]
for j,u in enumerate(U):
 expr=s.Poly(s.cancel((1+z)**degk*u.as_expr().subs(k,s.Rational(q0)/(1+z))),x,z)
 polys.append([((e[0],e[1]),Q(v)) for e,v in expr.terms()])
DZ=max(k for jj in polys for (i,k),_ in jj)
print('source numerator z degree',DZ,'denominator power',degk,flush=True)
def add(a,b):return a[0]+b[0],a[1]+b[1]
def mul(a,c):return a[0]*c,a[1]*c
M=[(Q(0),1/(1-q0)),(-1/q0,1/(q0*(1-q0)))]
for j in range(N+20):
 v=add(mul(M[-1],1+j*(1+q0)),mul(M[-2],-Q(2*j+1,2)))
 M.append(mul(v,1/(q0*Q(2*j+1,2))))
u=Q(1);d=m=Q(0)
for i in range(500):
 d+=u;m+=u*Q(2*i+1,2*i+2);u*=q0*Q(2*i+1,2*i+2)**2
tail=u/(1-q0)
elo,ehi=1-q0*(m+tail)/d,1-q0*m/(d+tail)
Frow=[]
for n in range(N+1):
 v=[(Q(0),Q(0))]*(DZ+1)
 for j in range(min(3,n)+1):
  ff=Q(factorial(n)//factorial(n-j),n+1)
  for (i,p),c in polys[j]:
   v[p]=add(v[p],mul(M[n-j+i],ff*c))
 Frow.append(v)
Hrow=[]
for n in range(N+1):
 v=[(Q(0),Q(0))]*(DZ+1)
 for j in range(n+1):
  f=(-1)**j*comb(n,j)
  v=[add(a,mul(b,f)) for a,b in zip(v,Frow[j])]
 Hrow.append(v)
Rrow=[[add(add(a,mul(b,-2)),c) for a,b,c in zip(Frow[n],Frow[n+1],Frow[n+2])] for n in range(N-1)]
V=[(Q(0),Q(0))]*(DZ+1)
for n in range(100):V=[add(a,mul(b,Q(13**n,factorial(n)))) for a,b in zip(V,Hrow[n])]
def transform(row,lo,hi,d=None):
 if d is None:d=len(row)-1
 r=[]
 for i in range(d+1):
  w=0
  for j in range(i+1):
   for k in range(j,len(row)):
    w+=row[k]*comb(k,j)*lo**(k-j)*(hi-lo)**j*Q(comb(i,j),comb(d,j))
  r.append(w)
 return r
def bounds(rows,lo,hi):
 a,b=zip(*rows);al=transform(a,lo,hi);bl=transform(b,lo,hi)
 v=[a0+b0*e for a0,b0 in zip(al,bl) for e in [elo,ehi]]
 return min(v),max(v)
def sgr(rows,l,h):
 a,b=bounds(rows,l,h);return '+' if a>0 else '-' if b<0 else '?'

assert degk==5
Mtot=Q(10000) # verified independently by exact density/mass companion.
Z0=Q(79,100);lo=Q(4,5);hi=Q(161,200);n0=80
assert bounds(Hrow[0],Z0,hi)[0]>0
def diffrow(a,b,alpha):
 return [add(x,mul(y,-alpha)) for x,y in zip(a,b)]
assert all(bounds(Hrow[n],lo,hi)[1]<0 for n in range(2,13))
assert all(bounds(diffrow(Hrow[n+1],Hrow[n],Q(n,n+1)),lo,hi)[0]>0 for n in range(12,80))
Ltail=bounds(Hrow[n0],lo,hi)[0]
assert Ltail>Mtot*Q(2,3)**(n0-2)
assert all(bounds(Rrow[n],lo,hi)[1]<0 for n in range(n0))
Rtail=bounds(Rrow[n0],lo,hi)[1]
assert -Rtail>Mtot*Q(4,5)**n0
VU=bounds(V,lo,hi)[1]+Mtot*Q(11,4)**13*Q(13**100,factorial(100))
assert VU<0
print('uniform exact three simple roots on z in [4/5,161/200]',float(Ltail),float(Rtail),float(VU),flush=True)
assert all(bounds(Hrow[n],Z0,Z0)[0]>0 for n in range(n0))
assert bounds(Hrow[n0],Z0,Z0)[0]>Mtot*Q(2,3)**(n0-2)
print('exact zero negative-phase roots at z=79/100; finite negative multiple-root crossing forced along intervening fixed-q arc',flush=True)

