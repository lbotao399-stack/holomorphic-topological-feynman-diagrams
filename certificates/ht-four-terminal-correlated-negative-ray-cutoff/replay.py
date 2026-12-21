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


Q=s.symbols('Q')

F=[]
for j,u in enumerate(U):
 f=s.Poly(s.cancel((1+z)**3*u.as_expr().subs(k,Q/(1+z))/(1+z-Q)**2/x**j),x,z,Q)
 F.append(f)

a=F[0].as_expr().subs(x,0)
assert s.factor(a-32*(z-1)*(z+1-2*Q))==0
assert s.expand(F[1].as_expr().subs(x,0)-2*a)==0
assert s.expand(F[0].diff(x).as_expr().subs(x,0)+2*Q*a)==0
assert s.expand(F[1].diff(x).as_expr().subs(x,0)+4*Q*a)==0
for j in (2,3):
 assert F[j].as_expr().subs(x,0)==0
 assert F[j].diff(x).as_expr().subs(x,0)==0
assert s.factor(F[3].as_expr().subs(x,1)-8*(z-1)**3*(Q-1)**2*(z+1-2*Q))==0
for j in range(4):
 assert s.Poly(F[j].as_expr(),x,z,Q).degree(x)<=7

from fractions import Fraction as FF

from fractions import Fraction as FF
box=((FF(0),FF(1)),(FF(5,6),FF(10,11)),(FF(0),FF(1,2)))
def maxabs(P):
 deg=P.degree_list()
 A=np.zeros(tuple(k+1 for k in deg),dtype=object)
 d=lcm(*(int(c.q) for c in P.coeffs()))
 for i,c in P.terms():A[i]=int(d*c)
 for i,((l,h),g) in enumerate(zip(box,deg)):
  M,v=transf(g,s.Rational(l),s.Rational(h))
  A=np.moveaxis(np.tensordot(np.array(M,dtype=object),A,axes=(1,i)),0,i)
  d*=v
 return FF(max(abs(v) for v in A.flat),d)
aj=[1,2,0,0]
fences=[]
for j,f in enumerate(F):
 p=s.Poly(s.cancel((f.as_expr()-aj[j]*a*(1-2*Q*x))/x**2),x,z,Q)
 r=maxabs(p)
 print(j,r,float(r),flush=True)
 fences.append(r)
print('exact residual numerator bounds',fences,flush=True)

assert fences == list(map(FF,['31993/1296','7007/216','37/108','11/162']))
cj=[1,2,0,0]
M=list(map(FF,['79','109','1','1/5']))
assert all(FF(17,6)*(f+3*c)<h for f,c,h in zip(fences,cj,M))
K=[FF(1,2),FF(5,4),FF(35,8),FF(315,16)]
assert sum(a*b for a,b in zip(K,M))==FF(2945,16)
assert FF(956,5*100**3)+FF(561,5*100**2)+FF(8,5*100)+FF(1,5)<FF(1,4)
assert FF(factorial(9)*2**7,100**4*10**1)<FF(1,20)
assert FF(52,35)+FF(32,363)>FF(11,7)
assert FF(80,33)*((1-FF(1,4))*FF(503,512)-FF(1,4))*FF(1,2)==FF(4985,8448)
assert FF(2945,16)+FF(1,20)==FF(14729,80)
assert FF(4985,8448)*320>FF(14729,80)
print('all rational cutoff constants verified for s>=320')
