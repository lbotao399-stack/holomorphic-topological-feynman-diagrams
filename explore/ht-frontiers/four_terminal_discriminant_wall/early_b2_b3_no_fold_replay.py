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
from math import prod
RR,ZZ,KK,YY=ring('zz,kk,yy', s.ZZ)
M,N=86,35
SS=10**72
du=lcm(*(int(c.q) for u in U for c in u.coeffs()))
unorm=sum(F(abs(c)) for u in U for c in u.coeffs())
B=F(9,16);Rmax=F(2)
tilt=B**(M+1)*(F(2*M+3)/(1-B)+2*B/(1-B)**2)
# The tilt and exponential are below 5 and 21, respectively.
assert (1+F(1,2))*F(3,8)==B
jprod=2**3+2*3*2**2+6*2
et=8*Rmax**(N-1)/factorial(N-1)
E=8*unorm*jprod*(8*tilt+4*et)+16*unorm*2**(N+6)*(N+3)**2*(M+1)*(N+1)/SS
eps=F(1,10**8);assert E<eps
print('uniform abs error',float(E),flush=True)
mom=[F(comb(2*i,i),4**i) for i in range(M+N+20)]
co=[F((2*m+1)*comb(2*m,m),4**m) for m in range(M+1)]

from collections import defaultdict
pp=defaultdict(int)
pairs={}
for j,u in enumerate(U):
 for (ix,iz,ik),c in u.terms():
  key=(j,ix)
  if key not in pairs:
   tab=[]
   for m in range(M+1):
    seq=[int(SS*co[m]*mom[ix+m+n]/(factorial(n)*(j+n+1))) for n in range(N+1)]
    tab.append(seq)
   pairs[key]=tab
  cu=int(c*du)
  for m,seq in enumerate(pairs[key]):
   for i in range(m+1):
    w=cu*comb(m,i)
    for n,a in enumerate(seq):
     pp[(i+iz,m+ik,n+j)]+=w*a
P=RR.from_dict({m:a for m,a in pp.items() if a})
print('degrees',P.degrees(),flush=True)
D=P.diff(YY)-P;DD=D.diff(YY)-D
def axis_matrix(field,box):
 deg=tuple(field.degree(g) for g in RR.gens)
 X=np.zeros(tuple(d+1 for d in deg),dtype=object)
 for idx,c in field.items(): X[idx]=int(c)
 fac=du*SS
 for i in sorted(range(len(box)),key=lambda j:(box[j][0]!=box[j][1],deg[j])):
  (l,h),d=box[i],deg[i]
  T,k0=transf(d,s.Rational(l),s.Rational(h))
  if l==h:T=T[:1]
  X=np.moveaxis(np.tensordot(np.array(T,dtype=object),X,axes=(1,i)),0,i)
  fac*=k0
 return X,fac
def split_integer(A,axis):
 a=np.moveaxis(A,axis,0)
 d=len(a)-1;L=[a[0]*2**d];R=[a[-1]*2**d]
 for i in range(1,d+1):
  a=a[:-1]+a[1:];L.append(a[0]*2**(d-i));R.append(a[-1]*2**(d-i))
 return tuple(np.moveaxis(np.asarray(v,dtype=object),0,axis) for v in (L,R[::-1])),2**d
def certify(field,box,sg,tag):
 W,sc=axis_matrix(sg*field,box)
 S=[(W,sc,0)];bs=[];ii=0
 axes=[i for i,(l,h) in enumerate(box) if l!=h]
 while S:
  X,f,d=S.pop();l=F(min(X.flat),f)
  if l>eps:bs.append(l);continue
  if d>=17:print('failed',tag,d,float(l),flush=True);assert False
  ss,fac=split_integer(X,axes[d%len(axes)])
  S.extend((a,f*fac,d+1) for a in ss)
 print(tag,len(bs),float(min(bs)),flush=True)
a,b,lo,hi,L,R=('2.0','3.0','0','.60','-1.7','1.4')
Z=(1/F(b),1/F(a)); K=(F(0),F(3,8)); L,R=F(L),F(R)
certify(DD,(Z,K,(L,L)),1,'left curvature')
certify(DD,(Z,K,(R,R)),-1,'right curvature')
certify(D,(Z,K,(L,R)),-1,'negative maximum slope')
certify(P,(Z,K,(F(0),F(0))),1,'positive origin')
print('EXIT successful broad low-t ratio separator',flush=True)

