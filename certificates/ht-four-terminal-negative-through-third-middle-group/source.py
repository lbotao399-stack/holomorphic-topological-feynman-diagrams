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

# Differentiate A and the factor e^(−xi), both at xi=0. At this
# phase there is no exponential Taylor error or nonzero-phase series.
W=s.Poly((x/2-1)*U[0].as_expr()+U[1].as_expr()/2,x,z,k)
M=70
SS=10**48
du=lcm(*(int(c.q) for c in W.coeffs()))
unorm=sum(F(abs(c)) for c in W.coeffs())
assert unorm<6490000
beta=F(1,2)
assert (1+F(25,26))*F(1,4)<beta
tail=beta**(M+1)*(F(2*M+3)/(1-beta)+2*beta/(1-beta)**2)
eps=F(1,10**6)
err=unorm*(tail+F(M+1,SS))
assert err<eps/2
print('absolute derivative enclosure budget',float(err),flush=True)
mu=[F(comb(2*i,i),4**i) for i in range(M+W.degree(x)+1)]
binom=[(2*m+1)*mu[m] for m in range(M+1)]
qq=[((1+ZZ)*KK)**m for m in range(M+1)]
poly=RR.zero
for (ix,iz,ik),c in W.terms():
 pp=sum((int(SS*binom[m]*mu[ix+m])*qq[m] for m in range(M+1)),RR.zero)
 poly+=pp*int(c*du)*ZZ**iz*KK**ik

def axis_matrix(field,box):
 deg=tuple(field.degree(g) for g in RR.gens)
 X=np.zeros(tuple(d+1 for d in deg),dtype=object)
 for idx,c in field.items(): X[idx]=int(c)
 fac=du*SS
 for i,((l,h),d) in enumerate(zip(box,deg)):
  T,k0=transf(d,s.Rational(l),s.Rational(h))
  X=np.moveaxis(np.tensordot(np.array(T,dtype=object),X,axes=(1,i)),0,i)
  fac*=k0
 return X,fac
def split_integer(A,axis):
 a=np.moveaxis(A,axis,0)
 d=len(a)-1;L=[a[0]*2**d];R=[a[-1]*2**d]
 for i in range(1,d+1):
  a=a[:-1]+a[1:];L.append(a[0]*2**(d-i));R.append(a[-1]*2**(d-i))
 return tuple(np.moveaxis(np.asarray(v,dtype=object),0,axis) for v in (L,R[::-1])),2**d
def certify(field,box,tag):
 W,sc=axis_matrix(field,box);S=[(W,sc,0)];bs=[]
 while S:
  X,f,d=S.pop();l=F(min(X.flat),f)
  if l>eps:bs.append(l);continue
  if d>=16:print('failed',tag,d,float(l),flush=True);assert False
  ss,fac=split_integer(X,d%2);S.extend((a,f*fac,d+1) for a in ss)
 print(tag,len(bs),float(min(bs)),flush=True)




# k=t/(1+t) spans [1/5,1/4]; inherited positive factors do not depend on xi.
box=((F(10,11),F(25,26)),(F(1,5),F(1,4)))
certify(poly,box,'positive actual G prime(0)')
print('negative patch origin derivative guard passes',flush=True)
