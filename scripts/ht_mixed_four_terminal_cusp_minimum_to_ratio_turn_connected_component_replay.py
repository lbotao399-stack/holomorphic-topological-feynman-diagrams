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

M,N=59,28
from collections import defaultdict
S=2**(4*M+2*max(u.degree(x) for u in U)+2*N+6)*factorial(N+4)*7**M
mu=[R(comb(2*n,n),4**n) for n in range(M+N+20)]
alpha=[sum((2*j+1)*mu[j]*comb(j,n)*R(10)**n*(-3)**(j-n)/7**j for j in range(n,M+1)) for n in range(M+1)]
A=defaultdict(int)
from functools import lru_cache
@lru_cache(None)
def jetc(i,j,n,m):
 return S*alpha[n]*mu[i+n+m]/((m+j+1)*factorial(m))
for j,P in enumerate(U):
 for (i,g,l),v in P.terms():
  for n in range(M+1):
   for m in range(N+1):
    ck=v*jetc(i,j,n,m)
    assert ck.q==1
    ck=int(ck)
    for u in range(n+1):
     A[g+u,l+n,m+j]+=ck*comb(n,u)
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

M,N=66,32
from collections import defaultdict
S=2**(4*M+2*max(u.degree(x) for u in U)+2*N+6)*factorial(N+4)*7**M
mu=[R(comb(2*n,n),4**n) for n in range(M+N+20)]
alpha=[sum((2*j+1)*mu[j]*comb(j,n)*R(10)**n*(-3)**(j-n)/7**j for j in range(n,M+1)) for n in range(M+1)]
A=defaultdict(int)
from functools import lru_cache
@lru_cache(None)
def jetc(i,j,n,m):
 return S*alpha[n]*mu[i+n+m]/((m+j+1)*factorial(m))
for j,P in enumerate(U):
 for (i,g,l),v in P.terms():
  for n in range(M+1):
   for m in range(N+1):
    ck=v*jetc(i,j,n,m)
    assert ck.q==1
    ck=int(ck)
    for u in range(n+1):
     A[g+u,l+n,m+j]+=ck*comb(n,u)
D=defaultdict(int)
K=defaultdict(int)
for (i,j,l),v in A.items():
 D[i,j,l]-=v
 if l:D[i,j,l-1]+=l*v
 K[i,j,l]+=(3-j)*v
 if j:K[i,j-1,l]+=j*v
def comb_poly(B,C,a,b):
 R0=defaultdict(lambda:R(0))
 for k,v in B.items():R0[k]+=a*v
 for k,v in C.items():R0[k]+=b*v
 return R0


M,N,L=60,24,36
qrad=R(3,7)
phase0=R(-5,2)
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
D=defaultdict(int); Z=defaultdict(int); DZ=defaultdict(int)
for (i,j,l),v in A.items():
 D[i,j,l]-=v
 if l:D[i,j,l-1]+=l*v
 if i:Z[i-1,j,l]+=i*v
for (i,j,l),v in D.items():
 if i:DZ[i-1,j,l]+=i*v
import numpy as np
eps=R(1,10**6)
assert (1+1/R('2.965'))*R('.78')/R('1.78')<R(3,5)
assert 10**9*(30*(M+2)**2*qrad**M/(1-qrad)**3+100*R(6,5)**(N+4)/factorial(N)+100*R(5,2)**(L+4)/factorial(L))<eps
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
def chk(tag,P,sg,*args):
 A,s=face(P,*args)
 val=R(min((sg*x for x in A.flat)),s)
 print(tag,float(val),flush=True)
 assert val>eps
chk('global F_z',Z,1,'2.965','4.82','.270','.780','-3.60','-1.33')
chk('gate-strip D_z',DZ,-1,'2.965','3.35','.742','.780','-1.68','-1.33')
chk('gate-strip left D',D,-1,'2.965','3.35','.742','.780','-3.60','-3.60')
chk('gate-strip right ratio F',A,-1,'3.35','3.35','.742','.780','-2.25','-2.25')
charts=[
 (".270",".400","4.60","4.82","-3.30","-2.80","-3.135"),
 (".400",".500","4.38","4.71","-3.40","-2.60","-3.085"),
 (".500",".580","4.09","4.49","-3.50","-2.30","-3.010"),
 (".580",".650","3.76","4.20","-3.60","-1.80","-2.895"),
 (".650",".673","3.63","3.85","-3.20","-2.10","-2.772"),
 (".673",".695","3.51","3.73","-3.20","-1.95","-2.715"),
 (".695",".717","3.38","3.60","-3.20","-1.70","-2.632"),
 (".717",".730","3.29","3.46","-3.00","-1.70","-2.526"),
 (".730",".739","3.24","3.36","-2.80","-1.80","-2.445"),
 (".739",".742","3.215","3.30","-2.70","-1.90","-2.391"),
]
for L,H,B0,B1,a,b,s0 in charts:
 print('chart',L,H,B0,B1,flush=True)
 chk('left D',D,-1,B0,B1,L,H,a,a)
 chk('right D',D,1,B0,B1,L,H,b,b)
 chk('low ratio full F',A,1,B0,B0,L,H,a,b)
 chk('high ratio sampled phase F',A,-1,B1,B1,L,H,s0,s0)
