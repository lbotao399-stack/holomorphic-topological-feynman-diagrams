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





import numpy as np
from itertools import product
RR,ZZ,KK=ring('zz,kk', s.ZZ)
M,N=120,105
SS=10**164
du=lcm(*(int(c.q) for u in U for c in u.coeffs()))
unorm=sum(F(abs(c)) for u in U for c in u.coeffs())
B=F(1,2);Rmax=F(18)
tilt=B**(M+1)*(F(2*M+3)/(1-B)+2*B/(1-B)**2)
assert F(51,26)*F(1001,4001)<B and (1-B)**3>F(1,25)
# (1-qx)^(-3/2)<5; exp(18)<(11/4)^18<10**8.
et=10**8*Rmax**N/factorial(N)
Err=16*unorm*(Rmax+1)**4*(10**8*tilt+5*et)+32*unorm*Rmax**(N+5)*(M+1)*(N+1)*(N+5)**2/SS
eps=F(1,10**6);assert 50*Err<eps
print('uniform max sign error',float(Err),flush=True)
import json,sys
h=18
ixmax=max(int(u.degree(x)) for u in U)
S=M+ixmax+N
mu_num=[comb(2*i,i) for i in range(S+1)]
four=[4**i for i in range(S+1)]
fn=[factorial(i) for i in range(N+1)]
fprintf=lambda n,j: (h**n*fn[N]//fn[n])
jdata=[]
for j in range(len(U)):
 ell=lcm(*range(j+1,N+j+2))
 D=fn[N]*four[S]*ell
 W=[fprintf(n,j)*(ell//(n+j+1))*four[S-n] for n in range(N+1)]
 jdata.append((D,W))

@lru_cache(None)
def Bnum(j,shift):
 D,W=jdata[j]
 num,rem=divmod(sum(w*mu_num[shift+n] for n,w in enumerate(W)),four[shift])
 assert rem==0
 return num

for j,m,ix in [(0,0,0),(3,M,ixmax),(1,M//2,min(1,ixmax))]:
 shift=ix+m
 ref=sum(F(h**n*mu_num[shift+n],fn[n]*four[shift+n]*(n+j+1)) for n in range(N+1))
 assert F(Bnum(j,shift),jdata[j][0])==ref
print('exact integer shifted moment preflight passes',flush=True)

qq=[((1+ZZ)*KK)**m for m in range(M+1)]
@lru_cache(None)
def epoly(j,ix):
 D,_=jdata[j]
 ret=RR.zero
 for m,v in enumerate(qq):
  a=SS*(2*m+1)*mu_num[m]*h**j*Bnum(j,ix+m)//(four[m]*D)
  ret+=a*v
 return ret
P=RR.zero
for j,u in enumerate(U):
 for (ix,iz,ik),c in u.terms():
  a=c*du
  assert a.q==1
  P+=epoly(j,ix)*int(a)*ZZ**iz*KK**ik
payload={'phase':h,'scale':str(du*SS),'degree':[P.degree(ZZ),P.degree(KK)],
         'terms':[[list(idx),str(c)] for idx,c in sorted(P.items())]}
with open(sys.argv[1],'x') as f:json.dump(payload,f,separators=(',',':'))
print('integer source polynomial degree receipt',payload['degree'],'terms',len(payload['terms']),flush=True)
import os
os._exit(0)
