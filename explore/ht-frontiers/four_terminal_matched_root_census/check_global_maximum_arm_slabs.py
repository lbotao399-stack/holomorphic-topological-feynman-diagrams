from pathlib import Path
import sys,json,hashlib
from math import comb,factorial
from fractions import Fraction as F
from functools import lru_cache
from collections import defaultdict
S=2**96
def I(a,b=None):
 l=F(a)*S;u=F(a if b is None else b)*S
 return l.__floor__(),u.__ceil__()
def add(a,b):return a[0]+b[0],a[1]+b[1]
def neg(a):return -a[1],-a[0]
def mul(a,b):
 P=[a[i]*b[j] for i in range(2) for j in range(2)];return min(P)//S,-(-max(P)//S)
def div(a,d):
 assert d>0
 return a[0]//d,-(-a[1]//d)
def h(C,x):
 a=(0,0)
 for v in reversed(C):a=add(mul(a,x),v)
 return a
def acc(P,i,c):
 if c!=(0,0):P[i]=add(P.get(i,(0,0)),c)
def con(P,Q):
 O={}
 for (i,j),c in P.items():
  for (a,b),d in Q.items():acc(O,(i+a,j+b),mul(c,d))
 return O
raw=Path(sys.argv[1]).read_bytes()
assert hashlib.sha256(raw).hexdigest()=='c181f3112f6b8b165727214f51c9a0273bb06851f09cc71fb8117cb155aeb413'
U=json.loads(raw)
GROUP=int(sys.argv[2]); assert 0<=GROUP<3
centers=[['.188','.368','-.45'],['.117','.299','-.35'],['.048','.175','-.27']]
domains=[['.1572','.218822','.347243','.387979','-.5','-.4'],['.071099','.164226','.245630','.351588','-.4','-.3'],['.01766','.078259','.095815','.253981','-.3','-.24']]
zc,kc,vc=map(F,centers[GROUP]);q0=(1+zc)*kc
za,zb,ka,kb,va,vb=map(F,domains[GROUP])
A=16;B=10;N=108;J=24
alpha=F(3,2)
mu=[F(comb(2*j,j),4**j) for j in range(N+J+A+B+15)]
def C(n,alpha):
 a=F(1)
 for j in range(n):a*=F(alpha+j,j+1)
 return a
Q=I(q0)
@lru_cache(None)
def wm(a,i):
 cc=[I(C(n,alpha+a)*mu[n+i]) for n in range(N+1)]
 a0,a1=h(cc,Q);rho=F(7,10)
 assert q0*F(alpha+a+N+1,N+2)<rho
 T=I(C(N+1,alpha+a)*q0**(N+1)/(1-rho))[1]
 return a0,a1+T
EP=[I(vc**m/factorial(m)) for m in range(J+1)]
@lru_cache(None)
def kernel(a,b,i,j):
 # the b added powers are from (xs)^b, and a from q derivative.
 R=(0,0)
 for m,f in enumerate(EP):
  R=add(R,div(mul(f,wm(a,i+a+b+m)),j+b+m+1))
 # |d^J exp at negative argument|<=1; angular weight <=3^(a+2).
 T=I(F(3**(a+2))*abs(vc)**(J+1)/factorial(J+1))[1]
 R=add(R,(-T,T))
 return mul(R,I(C(a,alpha)/factorial(b)))
Wq={(1,0):I(kc),(0,1):I(1+zc),(1,1):I(1)}
QP=[{(0,0):I(1)}]
for a in range(A):QP.append(con(QP[-1],Wq))
P={}
for j,Uj in enumerate(U):
 L=defaultdict(dict)
 for ((i,z,k),n,d) in Uj:
  for p0 in range(z+1):
   for p1 in range(k+1):
    acc(L[i],(p0,p1),I(F(n,d)*comb(z,p0)*comb(k,p1)*zc**(z-p0)*kc**(k-p1)))
 for i,L0 in L.items():
  for a,Qa in enumerate(QP):
   Qza=con(L0,Qa)
   Cv={}
   for b in range(B+1):
    c=kernel(a,b,i,j)
    for l in range(j+1):
     acc(Cv,b+l,mul(c,I(comb(j,l)*vc**(j-l))))
   for (z,k),c in Qza.items():
    for v,h0 in Cv.items():acc(P,(z,k,v),mul(c,h0))
def diff(P,d):
 return {I[:d]+(I[d]-1,)+I[d+1:]:(c[0]*I[d],c[1]*I[d]) for I,c in P.items() if I[d]}
def prep(P):
 assert set(v[0] for v in P)==set(range(max(v[0] for v in P)+1))
 G=defaultdict(lambda:defaultdict(dict))
 for (z,k,v),c in P.items():G[z][k][v]=c
 return [[[V.get(v,(0,0)) for v in range(max(V)+1)] for k,V in sorted(S0.items())] if set(S0)==set(range(max(S0)+1)) else [[S0[k].get(v,(0,0)) for v in range(max(S0[k])+1)] if k in S0 else [(0,0)] for k in range(max(S0)+1)] for z,S0 in sorted(G.items())]
def Ev(P,Z,K,V):
 return h([h([h(Vj,V) for Vj in Ki],K) for Ki in P],Z)
# Each sparse derivative retains contiguous z-degree rows.
PP=[prep(p) for p in [P,diff(P,2),diff(P,0),diff(P,1),diff(diff(P,0),2),diff(diff(P,1),2),diff(diff(P,2),2),diff(diff(diff(P,2),2),2),diff(diff(diff(P,0),2),2),diff(diff(diff(P,1),2),2)]]
assert all(len(Q)>0 for Q in PP)
# Exact outer kernel Taylor remainder and U coefficient bounds.
qrad=max(abs(za*ka+ka-q0),abs(zb*kb+kb-q0))
r=qrad/(1-q0); s=max(abs(va-vc),abs(vb-vc));vmax=max(abs(va),abs(vb))
assert r< F(17,100)
def W(p):return [8,24][p]
assert (1-q0-qrad)**3>F(1,W(0)**2)
assert (1-q0-qrad)**5>(alpha/W(1))**2
def rem(a,p):
 rho=F(1,5); assert r*F(alpha+A+1,A+2)*F(A+2,A+1)<rho
 T=C(A+1,alpha)*F(factorial(A+1),factorial(A+1-p))*r**(A+1-p)*3**(2+p)/(1-rho)
 return T+W(p)*s**(B+1-a)/factorial(B+1-a)
N0=[sum(F(abs(n),d)*zb**z*kb**k for ((i,z,k),n,d) in u) for u in U]
NZ=[sum(F(abs(n),d)*z*zb**(z-1)*kb**k for ((i,z,k),n,d) in u if z) for u in U]
NK=[sum(F(abs(n),d)*k*zb**z*kb**(k-1) for ((i,z,k),n,d) in u if k) for u in U]
def foot(N,a,p):
 return sum(N[j]*comb(a,l)*F(factorial(j),factorial(j-l))*vmax**(j-l)*rem(a-l,p) for j in range(4) for l in range(min(a,j)+1))
E=[foot(N0,a,0) for a in (0,1)]
E += [foot(N,a,0)+beta*foot(N0,a,1) for a in (0,1) for N,beta in [(NZ,kb),(NK,1+zb)]]
E += [foot(N0,2,0),foot(N0,3,0)]+[foot(N,2,0)+beta*foot(N0,2,1) for N,beta in [(NZ,kb),(NK,1+zb)]]
EB=[I(x)[1] for x in E]
print('absolute remainder ceilings in 1e12',[(x*10**12).__ceil__() for x in E],flush=True)
def enclosure(n,X):
 coords=[I(a-c,b-c) for (a,b),c in zip(X,[zc,kc,vc])]
 u=Ev(PP[n],*coords);return (u[0]-EB[n],u[1]+EB[n])
zz=(za,zb);kk=(ka,kb);vv=(va,vb)
def guard(mode,X):
 H=lambda n:enclosure(n,X)
 if mode=='Hz':return H(2)
 if mode=='minus Hxx':return neg(H(6))
 if mode=='minus D':return add(mul(H(3),H(4)),neg(mul(H(2),H(5))))
 if mode=='negative derivative of Hxx along fold':
  D=add(mul(H(2),H(5)),neg(mul(H(3),H(4))))
  C=add(mul(H(8),H(3)),neg(mul(H(9),H(2))))
  return add(mul(D,H(7)),mul(C,H(6)))
 if mode=='left -H':return neg(H(0))
 if mode=='right H':return H(0)
 return H(10) if mode=='lower R' else neg(H(10))
 H0,Hv=H(0),H(1)
 v0,v1=X[2];lam=I(F('.567')+F('.137')*v0,F('.567')+F('.137')*v1)
 R=add(Hv,neg(mul(lam,H0)))
 return R if mode=='lower R' else neg(R)
def cert(mode,X):
 todo=[(X,0)];N=dep=0;m=S
 act=[i for i,(a,b) in enumerate(X) if a!=b]
 while todo:
  Q,l=todo.pop();a,b=guard(mode,Q)
  if a>0:
   N+=1;dep=max(dep,l);m=min(m,a);continue
  assert b>0 and l<24,(mode,Q,l,a,b)
  i=act[l%len(act)];aa,bb=Q[i];mid=(aa+bb)/2
  todo+=[(Q[:i]+[(aa,mid)]+Q[i+1:],l+1),(Q[:i]+[(mid,bb)]+Q[i+1:],l+1)]
 print(mode,N,dep,m,flush=True)


slabs=[
 ['-.5 -.475 .201498 .218822 .378615 .387979 .610960 .204565',
  '-.475 -.45 .188331 .207279 .370200 .381280 .616742 .216738',
  '-.45 -.425 .173636 .194458 .359950 .373274 .624037 .232947',
  '-.425 -.4 .157200 .180175 .347243 .363564 .633590 .255425'],
 ['-.4 -.375 .138806 .164226 .331175 .351588 .646626 .288016',
  '-.375 -.35 .118282 .146400 .310402 .336533 .665203 .337555',
  '-.35 -.325 .095601 .126513 .282899 .317192 .692828 .416483',
  '-.325 -.3 .071099 .104488 .245630 .291751 .735367 .547373'],
 ['-.3 -.2875 .060645 .078259 .224548 .253981 .780536 .697937',
  '-.2875 -.275 .048152 .065745 .197187 .231701 .820987 .838634',
  '-.275 -.2625 .036024 .053187 .164988 .205481 .870133 1.017347',
  '-.2625 -.25 .024692 .040890 .127241 .174608 .927656 1.236482',
  '-.25 -.245 .021654 .028217 .113430 .134899 .971084 1.410195',
  '-.245 -.24 .017660 .023909 .095815 .118545 .996924 1.515665']]
for row in slabs[GROUP]:
 v0,v1,z0,z1,k0,k1,a,b=map(F,row.split());Z=(z0,z1);K=(k0,k1);V=(v0,v1)
 assert za<=z0<z1<=zb and ka<=k0<k1<=kb and va<=v0<v1<=vb
 RP=dict(diff(P,2))
 for (i,j,l),x in P.items():
  acc(RP,(i,j,l),neg(mul(I(a+b*vc),x)))
  acc(RP,(i,j,l+1),neg(mul(I(b),x)))
 PP[10:]=[prep(RP)]
 EB[10:]=[I(E[1]+max(abs(a+b*v) for v in V)*E[0])[1]]
 print('slab',v0,v1,flush=True)
 cert('Hz',[Z,K,V]);cert('minus D',[Z,K,V]);cert('minus Hxx',[Z,K,V])
 cert('left -H',[(z0,z0),K,V]);cert('right H',[(z1,z1),K,V])
 cert('lower R',[Z,(k0,k0),V]);cert('upper -R',[Z,(k1,k1),V])
print('PASS exact maximum continuation group',GROUP)
