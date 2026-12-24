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
def bcoef(cs,lo,hi):
 d=len(cs)-1
 loc=[sum(cs[i]*comb(i,a)*lo**(i-a)*(hi-lo)**a for i in range(a,d+1)) for a in range(d+1)]
 return [sum(loc[a]*R(comb(i,a),comb(d,a)) for a in range(i+1)) for i in range(d+1)]
def bound(A,z0,z1,k0,k1):
 ds=max(i for i,j in A);es=max(j for i,j in A)
 B=[bcoef([A.get((i,j),0) for j in range(es+1)],k0,k1) for i in range(ds+1)]
 C=[bcoef([B[i][j] for i in range(ds+1)],z0,z1) for j in range(es+1)]
 return min(v for c in C for v in c),max(v for c in C for v in c)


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

from collections import defaultdict
M,N,L=60,22,55
qrad=R(3,7)
phase0=R(-5)
xdeg=max(P.degree(x) for P in U)
S=2**(4*M+2*xdeg+2*N+3*L+12)*factorial(N+L+4)*7**M
mu=[R(comb(2*n,n),4**n) for n in range(M+N+L+30)]
alpha=[sum((2*j+1)*mu[j]*comb(j,n)*R(10)**n*(-3)**(j-n)/7**j for j in range(n,M+1)) for n in range(M+1)]
@lru_cache(None)
def ebase(k,w):
 return sum(phase0**l*mu[k+l]/((w+l+1)*factorial(l)) for l in range(L+1))
A=defaultdict(int)
for j,P in enumerate(U):
 for (i,g,l),v in P.terms():
  for n in range(M+1):
   co=S*v*alpha[n]
   for m in range(N+1):
    base=co*ebase(i+n+m,j+m)/factorial(m)
    for rr in range(j+1):
     term=base*comb(j,rr)*phase0**(j-rr)
     assert term.q==1
     c=int(term)
     for uu in range(n+1):
      A[g+uu,l+n,m+rr]+=c*comb(n,uu)
D=defaultdict(int); Z=defaultdict(int); E=defaultdict(int)
for (i,j,l),v in A.items():
 D[i,j,l]-=4*v
 if l:D[i,j,l-1]+=25*l*v
 if i:Z[i-1,j,l]+=i*v
for (i,j,l),v in D.items():
 E[i,j,l]-=4*v
 if l:E[i,j,l-1]+=25*l*v
import numpy as np
eps=R(1,10**6)
assert (1+1/R('1.395'))*R('.41')/R('1.41')<R(3,5)
assert 10**9*(30*(M+2)**2*qrad**M/(1-qrad)**3+100*R(6,5)**(N+4)/factorial(N)+100*R(5)**(L+4)/factorial(L))<eps
def face(P,B0,B1,T0,T1,x0,x1):
 B0,B1,T0,T1,x0,x1=map(R,[B0,B1,T0,T1,x0,x1])
 bounds=((1/B1,1/B0),(T0/(1+T0),T1/(1+T1)),(x0-phase0,x1-phase0))
 D=tuple(max(j[ax] for j in P) for ax in range(3))
 M=np.zeros(tuple(d+1 for d in D),dtype=object)
 for j,v in P.items():M[j]=v
 sc=S
 for ax in sorted((0,1,2), key=lambda ax: bounds[ax][0]!=bounds[ax][1]):
  a,b=bounds[ax]
  R0,Q=transf(D[ax],a,b)
  if a==b:R0=R0[:1]
  M=np.moveaxis(np.tensordot(np.array(R0,dtype=object),M,axes=(1,ax)),0,ax)
  sc*=Q
 return M,sc

def chk(tag,P,sg,n,*args):
 A,s=face(P,*args)
 val=R(min((sg*x for x in A.flat)),s*n)
 print(tag,float(val),flush=True)
 assert val>eps
chk('global F_z',Z,-1,1,'1.395','1.605','0','.410','-5.80','-4.00')
charts=[
 ("0",".08","1.54","1.605","-4.95","-4.00","-4.48"),
 (".08",".16","1.50","1.56","-5.20","-4.10","-4.62"),
 (".16",".24","1.466","1.52","-5.35","-4.20","-4.75"),
 (".24",".32","1.432","1.485","-5.50","-4.35","-4.91"),
 (".32",".41","1.395","1.455","-5.80","-4.45","-5.11"),
]
for L,H,B0,B1,a,b,s0 in charts:
 print('chart',L,H,B0,B1,flush=True)
 chk('left weighted D',D,-1,25,B0,B1,L,H,a,a)
 chk('right weighted D',D,1,25,B0,B1,L,H,b,b)
 chk('weighted curvature',E,1,625,B0,B1,L,H,a,b)
 chk('high ratio full F',A,1,1,B1,B1,L,H,a,b)
 chk('low ratio sampled phase F',A,-1,1,B0,B0,L,H,s0,s0)
