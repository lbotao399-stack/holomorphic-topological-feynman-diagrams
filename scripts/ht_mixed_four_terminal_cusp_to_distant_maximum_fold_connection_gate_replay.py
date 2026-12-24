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

import numpy as np
Q=R(3,7)
assert 10**9*(30*(M+2)**2*Q**M/(1-Q)**3+R(100)*R(17,10)**(N+4)/factorial(N))<R(1,10**6)
eps=R(1,10**6)
degree=tuple(max(i[k] for i in A) for k in range(3))
mat=np.zeros(tuple(d+1 for d in degree),dtype=object)
for i,v in A.items():mat[i]=v
def box(bounds):
 B=mat; sc=S
 for axis in (2,1,0):
  L,Q=transf(degree[axis],*bounds[axis])
  B=np.moveaxis(np.tensordot(np.array(L,dtype=object),B,axes=(1,axis)),0,axis)
  sc*=Q
 return B,sc
def mul(P,ax,a,b):
 B,sc=P
 C=np.moveaxis(B,ax,0); n=C.shape[0]-1
 d=lcm(int(a.q),int(b.q))
 ar,br=int(a*d),int(b*d)
 w=np.zeros((n+2,*C.shape[1:]),dtype=object)
 for i in range(n+2):
  if i<=n:w[i]+=(n+1-i)*ar*C[i]
  if i>0:w[i]+=i*br*C[i-1]
 return np.moveaxis(w,0,ax),sc*(n+1)*d
def lift(P,shape):
 for j,n in enumerate(shape):
  while P[0].shape[j]<n:P=mul(P,j,R(1),R(1))
 return P
def plus(*args):
 shape=tuple(max(P[0].shape[j] for c,P in args) for j in range(3))
 terms=[(R(c),lift(P,shape)) for c,P in args]
 Q=lcm(*(int(c.q)*P[1] for c,P in terms))
 W=np.zeros(shape,dtype=object)
 for c,(V,d) in terms: W+=int(c*R(Q,d))*V
 return W,Q
def diff(P,ax,bounds):
 A,sc=P
 n=A.shape[ax]-1
 w=bounds[ax][1]-bounds[ax][0]
 Q=np.diff(A,axis=ax)*(n*int(w.q)),sc*int(w.p)
 return lift(Q,A.shape)
def section(P,axis,f):
 A,s=P
 E=np.moveaxis(A,axis,0); n=E.shape[0]-1
 if f==0:return np.expand_dims(E[0],axis),s
 if f==1:return np.expand_dims(E[-1],axis),s
 d=int(f.q);a=int(f.p);b=d-a
 W=np.zeros(E.shape[1:],dtype=object)
 for j in range(n+1):W+=comb(n,j)*a**j*b**(n-j)*E[j]
 return np.expand_dims(W,axis),s*d**n
def check(tag,P,sign=1):
 A,s=P
 val=R(min((sign*x for x in A.flat)),s)
 print(tag,float(val),flush=True)
 assert val>eps
def info(bounds):
 z,k,x=bounds
 omz=tuple(1-a for a in z);omk=tuple(1-a for a in k)
 B=box(bounds)
 D=plus((1,diff(B,2,bounds)),(-1,B))
 DD=plus((1,diff(D,2,bounds)),(-1,D))
 K=plus((1,mul(diff(D,1,bounds),1,*omk)),(3,D))
 def V(P):
  bz=mul(mul(P,0,*z),0,*z)
  zb=mul(mul(mul(diff(P,0,bounds),0,*omz),0,*z),0,*z)
  kn=mul(mul(mul(diff(P,1,bounds),0,*omz),1,*omk),1,*omk)
  p0=mul(mul(P,0,*omz),1,*omk)
  return plus((-1,bz),(-1,zb),(-R(3,20),kn),(-R(9,20),p0))
 check('curvature left',section(DD,2,R(0)))
 check('curvature right',section(DD,2,R(1)),-1)
 check('tilt derivative D',K)
 check('gate F direction',V(B))
 check('gate D direction',V(D))
 check('gate lower',section(D,1,R(0)),-1)
 check('gate upper',section(section(D,1,R(1)),2,R(1,2)))
charts=[
 ("2.965","3.015",".768",".782","-1.65","-1.33"),
 ("3.015","3.06",".759",".773","-1.65","-1.36"),
 ("3.06","3.11",".749",".765","-1.67","-1.37"),
 ("3.11","3.16",".739",".755","-1.67","-1.39"),
 ("3.16","3.21",".729",".745","-1.68","-1.41"),
 ("3.21","3.25",".720",".734","-1.66","-1.44"),
]

# One bulk certificate for the directional derivatives covers every gate.
bounds=((R(4,13),1/R('2.965')),(R('.72')/R('1.72'),R('.782')/R('1.782')),(R('-1.68'),R('-1.33')))
z,k,x=bounds
omz=tuple(1-a for a in z);omk=tuple(1-a for a in k)
B=box(bounds); D=plus((1,diff(B,2,bounds)),(-1,B))
K=plus((1,mul(diff(D,1,bounds),1,*omk)),(3,D))
def V(P):
 bz=mul(mul(P,0,*z),0,*z)
 zb=mul(mul(mul(diff(P,0,bounds),0,*omz),0,*z),0,*z)
 kn=mul(mul(mul(diff(P,1,bounds),0,*omz),1,*omk),1,*omk)
 p0=mul(mul(P,0,*omz),1,*omk)
 return plus((-1,bz),(-1,zb),(-R(3,20),kn),(-R(9,20),p0))
check('tilt derivative D on entire gate region',K)
check('F direction on entire gate region',V(B))
check('D direction on entire gate region',V(D))
def dphase(P):
 Z=defaultdict(int)
 for (i,j,l),v in P.items():
  Z[i,j,l]-=v
  if l:Z[i,j,l-1]+=l*v
 return Z
Dp=dphase(A); DDp=dphase(Dp)
def face(P,bounds):
 D=tuple(max(j[ax] for j in P) for ax in range(3))
 M=np.zeros(tuple(d+1 for d in D),dtype=object)
 for j,v in P.items():M[j]=v
 sc=S
 for ax in sorted((0,1,2), key=lambda ax: bounds[ax][0]!=bounds[ax][1]):
  a,b=bounds[ax]
  L,Q=transf(D[ax],a,b)
  if a==b:L=L[:1]
  M=np.moveaxis(np.tensordot(np.array(L,dtype=object),M,axes=(1,ax)),0,ax)
  sc*=Q
 return M,sc
for B0,B1,T0,T1,a,c in charts:
 print('gate',B0,B1,flush=True)
 B0,B1,T0,T1,a,c=map(R,[B0,B1,T0,T1,a,c])
 z=(1/B1,1/B0); k=(T0/(1+T0),T1/(1+T1))
 d=(a+c)/2
 check('curvature left',face(DDp,(z,k,(a,a))))
 check('curvature right',face(DDp,(z,k,(c,c))),-1)
 check('gate lower',face(Dp,(z,(k[0],k[0]),(a,c))),-1)
 check('gate upper',face(Dp,(z,(k[1],k[1]),(d,d))))
