# Next exact recentered finite-fold band: η=.233442 to .231842
All four independent cold jobs exited successfully: old interface, recentered groups 0 and 1, and physical phase normalization. The old .233442 side common seam independently replays EXIT0, holding the exact known old last-cell predictor midpoint and rebuilding its exact slopes. No replay of root's broad cold suite is needed to establish this interface. Our two new recentered groups verify five .00016-wide η cells each, covering the closed intervals if both groups exit successfully. Interior common nodes are rational and each cross-group seam uses literally the same fixed (η,z,ξ) interval box and shows local uniqueness in both independently compiled tensors. Combined with strict fallback min orientation, this preserves branch identity. Numerical seeds only propose rational centers.

## Old side glue (standalone exact old first interface)
Start from the [independently checked original six-cell checker](FIXED_ETA_SIX_MATCHED_CELLS_THROUGH_0_233442.md). Change its Newton loop from range(4) to range(0 if depth==77 else 4); replace the driver beginning at v0= with the following. Preserve old q/phase center, order, domain, and fixedpoint precision to reproduce its exact final predictor slopes. These old-side arithmetic signs use the original positive-series base moments.
```python
e0=F('.233522');z0=F('.9802027270903');x0=F(-915795776775713,5*10**13)
V,R=pt(z0,x0,e0)
az,ax=map(roundn,mv(R,[(1-z0)*V[3]/2,(1-z0)*V[5]/2]))
eta=F('.233442');zc0=F('.9802536064718');xc0=F('-18.34347828471')
rr=(F('.00000003'),F('.000015'))
C=prove((eta,eta),zc0,xc0,rr,77)
assert abs(z0+az*(eta-e0)-zc0)+rr[0]<F('.0000028')
assert abs(x0+ax*(eta-e0)-xc0)+rr[1]<F('.0014')
print('PASS EXACT OLD .233442 SHARED BOX INCLUDED',eta,zc0,xc0,az,ax,flush=True)
```
Author exact EXIT0 recorded: fixed common .233442 box z=.9802536064718±3e−8, ξ=−18.34347828471±1.5e−5 independently inserted into old tube. Reconstructed a_z=−795076576929/1250000000000, a_ξ=34375079536445041/100000000000000. New-side group 0 independently contracts the identical physical box. Middle group seam at η=.232642 likewise uses the identical box on both sides from the common seed table. The phase proof enforces H_z+η H_k/2<0 in every accepted tube; nonzero Jacobian and exact seams preserve strict minimum (not outside-chart whole-axis counts).

## New side portable exact replay
Pinned scaled_u.json, group 0 and group 1. These are the original checked positive-series base-moment version, no dependency on the later Legendre acceleration. Shared starting seam is eta .233442, final same radius if group 1 exits at eta .231842.
```python
from pathlib import Path
import sys,json,hashlib
from math import comb,factorial
from fractions import Fraction as F
from functools import lru_cache
from collections import defaultdict
S=2**200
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
GROUP=int(sys.argv[2]); assert 0<=GROUP<2
centers=[["0.9805076865061","0.4977286853234","-18.4848225068450"],["0.9810152230873","0.4977954180288","-18.7742301474800"]]
domains=[["0.9802386064718","0.9807767665403","0.4976801812010","0.4977771894457","-18.6361667289800","-18.3334782847100"],["0.9807467665403","0.9812836796343","0.4977471894457","0.4978436466119","-18.9322935659800","-18.6161667289800"]]
zc,kc,vc=map(F,centers[GROUP]);q0=(1+zc)*kc
za,zb,ka,kb,va,vb=map(F,domains[GROUP])
A=26;B=24;N=4600;J=185
alpha=F(3,2)
mu=[F(comb(2*j,j),4**j) for j in range(N+J+A+B+15)]
@lru_cache(None)
def C(n,alpha):
 return F(1) if n==0 else C(n-1,alpha)*F(alpha+n-1,n)
Q=I(q0)
@lru_cache(None)
def wm(a,i):
 lo,hi=I(mu[i]); l=h0=0
 p,d=q0.numerator,q0.denominator
 rho=F(1999,2000)
 for n in range(N+1):
  l+=lo;h0+=hi
  x=p*(2*n+3+2*a)*(2*(n+i)+1)
  y=d*4*(n+1)*(n+i+1)
  lo=lo*x//y; hi=-(-hi*x//y)
 assert q0*F(alpha+a+N+1,N+2)<rho
 return l,h0+2000*hi
EP=[I(vc**m/factorial(m)) for m in range(J+1)]
@lru_cache(None)
def kernel(a,b,i,j):
 # the b added powers are from (xs)^b, and a from q derivative.
 R=(0,0)
 for m,f in enumerate(EP):
  R=add(R,div(mul(f,wm(a,i+a+b+m)),j+b+m+1))
 # |d^J exp at negative argument|<=1; angular weight <=3^(a+2).
 T=I(F(150**(a+2))*abs(vc)**(J+1)/factorial(J+1))[1]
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
assert r< F(3,25)
assert 1-q0>F(1,150)
def W(p):return [2500,500000][p]
assert (1-q0-qrad)**3>F(1,W(0)**2)
assert (1-q0-qrad)**5>(alpha/W(1))**2
def rem(a,p):
 rho=F(1,5); assert r*F(alpha+A+1,A+2)*F(A+2,A+1)<rho
 T=C(A+1,alpha)*F(factorial(A+1),factorial(A+1-p))*r**(A+1-p)*150**(2+p)/(1-rho)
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
 if mode=='minus J conditional':return add(neg(mul(H(2),H(10))),mul(H(11),H(1)))
 if mode=='minus Hz':return neg(H(2))
 if mode=='minus J':return neg(add(mul(H(2),H(6)),neg(mul(H(4),H(1)))))
 if mode=='H':return H(0)
 if mode=='minus H':return neg(H(0))
 if mode=='J':return add(mul(H(2),H(6)),neg(mul(H(4),H(1))))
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







def rp(P,derr=F(0)):
 return prep(P),I(derr)[1]
def evaluate(G,X):
 P,b=G
 coords=[I(a-c,b-c) for (a,b),c in zip(X,[zc,kc,vc])]
 e=Ev(P,*coords);return e[0]-b,e[1]+b
def norms(u):
 return F(max(abs(u[0]),abs(u[1])),S)
def mid(a):return F(sum(a),2*S)
def param(z,e):return (1-e+e*z)/2
def prodInt(a,b):
 li=[i*j for i in a for j in b]
 return min(li),max(li)
P1=diff(P,2)
forms=[P,P1,diff(P,0),diff(P,1),diff(P1,0),diff(P1,1),diff(P1,2)]
def affine(c,zcross=(F(0),F(0)),constant=F(0)):
 Q={(0,0,0):I(constant)}
 err=F(0)
 for n,w in c.items():
  for i,a in forms[n].items():acc(Q,i,mul(I(w),a))
  err+=abs(w)*E[n]
 for n,w in zip((3,5),zcross):
  if not w:continue
  for (i,j,k),a in forms[n].items():acc(Q,(i+1,j,k),mul(I(w),a))
  err+=abs(w)*E[n]*max(abs(za-zc),abs(zb-zc))
 return rp(Q,err)
def box(z,x,e):
 k=(param(z[0],e[1]),param(z[1],e[0]))
 assert za<=z[0]<=z[1]<=zb and ka<=k[0]<=k[1]<=kb and va<=x[0]<=x[1]<=vb,(z,k,x)
 return [z,k,x]
def pt(z,x,e):
 k=param(z,e);X=box((z,z),(x,x),(e,e))
 V=[mid(enclosure(i,X)) for i in range(7)]
 J=[[V[2]+e*V[3]/2,V[1]],[V[4]+e*V[5]/2,V[6]]]
 a,b=J[0];c,d=J[1];det=a*d-b*c
 R=[[d/det,-b/det],[-c/det,a/det]]
 return V,R
def mv(M,U):return [sum(a*b for a,b in zip(row,U)) for row in M]
def roundn(x,n=10**14):return F((x*n).__floor__(),n)
def linrange(w,a,e0,L):return tuple(sorted([w+a*(l-e0) for l in L]))
def contains(B,C):return B[0]<=C[0]<=C[1]<=B[1]

# Directed quadratic Taylor model in three scaled variables (eta, z correction, xi correction).
from itertools import product
LMI=[p for p in product(range(3),repeat=3) if sum(p)<=2]
LMI.sort(key=lambda p:(sum(p),p))
KM={p:i for i,p in enumerate(LMI)}; Z0=(0,0)
def tzero():return ({},0)
def tc(C):return ({0:C},0) if C!=Z0 else ({},0)
def nb(C):return max(abs(C[0]),abs(C[1]))
def ta(F,G):
 T=dict(F[0])
 for i,c in G[0].items():acc(T,i,c)
 return T,F[1]+G[1]
@lru_cache(None)
def mij(i,j):return KM.get(tuple(a+b for a,b in zip(LMI[i],LMI[j])))
def tm(F,G):
 T={};rem=0
 for i,b in F[0].items():
  for j,c in G[0].items():
   u=mul(b,c);k=mij(i,j)
   if k is None:rem+=nb(u)
   else:acc(T,k,u)
 rem+=-(-(F[1]*sum(nb(a) for a in G[0].values())+G[1]*sum(nb(a) for a in F[0].values())+F[1]*G[1])//S)
 return T,rem
def tv(C,p):return ({KM[p]:I(C)},0)
def tn(P,extra=0):return F(sum(nb(c) for c in P[0].values())+P[1]+extra,S)
def thorner(A,X):
 P=tzero()
 for a in reversed(A):P=ta(tm(P,X),a)
 return P
def tcomp(A,z,x,e,az,ax,H,rz,rx):
 zz=ta(tc(I(z-zc)),ta(tv(az*H,(1,0,0)),tv(rz,(0,1,0))))
 xx=ta(tc(I(x-vc)),ta(tv(ax*H,(1,0,0)),tv(rx,(0,0,1))))
 eta0=tv(H,(1,0,0))
 dz=ta(tv(az*H,(1,0,0)),tv(rz,(0,1,0)))
 kk=ta(tc(I(param(z,e)-kc)),ta(tv((z-1+e*az)*H/2,(1,0,0)),ta(tv(e*rz/2,(0,1,0)),tm(tv(H/2,(1,0,0)),dz))))
 Q,b=A
 # The normalized arguments have exactly the chosen polynomial coordinates.
 zh=[]
 for K2 in Q:
  kz=[]
  for U2 in K2:
   kz.append(thorner([tc(c) for c in U2],xx))
  zh.append(thorner(kz,kk))
 return thorner(zh,zz),b
def prove(eall,zref,xref,radii,depth):
 e0=(eall[0]+eall[1])/2
 z,x=zref,xref
 for it in range(0 if depth==77 else 4):
  V,R=pt(z,x,e0)
  dz,dx=mv(R,V[:2])
  z=roundn(z-dz);x=roundn(x-dx)
 V,R0=pt(z,x,e0)
 az,ax=map(roundn,mv(R0,[(1-z)*V[3]/2,(1-z)*V[5]/2]))
 P0=box((z,z),(x,x),(e0,e0))
 # Preconditioned derivative polynomial: Fk coefficient includes exactly the z-zc shift.
 H=F(eall[1]-eall[0],2)
 ZZ=linrange(z,az,e0,eall);XX=linrange(x,ax,e0,eall)
 Zbig=(ZZ[0]-radii[0],ZZ[1]+radii[0]);Xbig=(XX[0]-radii[1],XX[1]+radii[1])
 E0=box(ZZ,XX,eall);E1=box(Zbig,Xbig,eall)
 R=[[roundn(w/radii[i],10**8) for w in q] for i,q in enumerate(R0)]
 bound=0
 dep = I(-H,H)
 for i,(r,s) in enumerate(R):

  gg=affine({0:r,1:s})
  U,UE=tcomp(gg,z,x,e0,az,ax,H,0,0)
  residual=tn(U,UE)
  alpha=0
  fk=affine({3:r,5:s})
  for j,RR in enumerate(radii):
   if j==0:
    J=affine({2:-RR*r,4:-RR*s,3:-RR*r*e0/2,5:-RR*s*e0/2},constant=F(i==j))
    M,ME=tcomp(J,z,x,e0,az,ax,H,*radii)
    FK,FKE=tcomp(fk,z,x,e0,az,ax,H,*radii)
    CC=tv(-RR*H/2,(1,0,0))
    M=ta(M,tm(CC,FK))
    ME+=I(F(RR*H,2)*F(FKE,S))[1]
   else:
    J=affine({1:-RR*r,6:-RR*s},constant=F(i==j))
    M,ME=tcomp(J,z,x,e0,az,ax,H,*radii)
   alpha+=tn(M,ME)
  print('predictor guard row',i,'residual',float(residual),'alpha',float(alpha),flush=True)
  bound=max(bound,residual+alpha)
 assert bound<1,(eall,float(bound),z,x,az,ax)
 print('PASS actual eta predictor tube',eall,'rplusalpha',float(bound),'center',z,x,flush=True)
 JZ=affine({2:F(1),3:e0/2})
 ZZsign=add(evaluate(JZ,E1),mul(I(-H/2,H/2),enclosure(3,E1)))
 assert ZZsign[1]<0
 # Return predictor and contraction for seam containment.
 return (e0,z,x,az,ax,radii,bound)

DATA=[["116721/500000","0.9802536064718","-18.34347828471"],["116641/500000","0.9803553317265","-18.39898231877"],["116561/500000","0.9804570114264","-18.45499650489"],["116481/500000","0.9805586445110","-18.51152746316"],["116401/500000","0.9806602299092","-18.56858192371"],["116321/500000","0.9807617665403","-18.62616672898"],["116241/500000","0.9808632533131","-18.68428883602"],["116161/500000","0.9809646891260","-18.74295531878"],["116081/500000","0.9810660728672","-18.80217337058"],["116001/500000","0.9811674034143","-18.86195030651"],["115921/500000","0.9812686796343","-18.92229356598"]]
rr=(F('.00000003'),F('.000015'))
def checkit(T,C,e):
 e0,z,x,az,ax,R,_=T
 assert C[0]==e and C[5]==rr
 assert abs(z+az*(e-e0)-C[1])+rr[0]<R[0]
 assert abs(x+ax*(e-e0)-C[2])+rr[1]<R[1]
def wall(j):
 e,z,x=map(F,DATA[j]);P=prove((e,e),z,x,rr,77)
 assert P[1]==z and P[2]==x
 print('EXACT COMMON BOUNDARY BOX',j,e,z,x,flush=True)
 return P
j0=GROUP*5
last=wall(j0)
for j in range(j0,j0+5):
 E0,Z0,X0=map(F,DATA[j]);E1,Z1,X1=map(F,DATA[j+1]);assert E0-E1==F('.00016')
 M=prove((E1,E0),(Z0+Z1)/2,(X0+X1)/2,(F('.0000028'),F('.0014')),0)
 checkit(M,last,E0)
 last=wall(j+1);checkit(M,last,E1)
 print('PASS MATCHED NEW ETA CELL',j,E1,E0,flush=True)
print('PASS NEW ETA BAND',GROUP,flush=True)
```

## Directed coordinate arithmetic at proposed final proved seam
If exact group 1 accepts the final seam, η=.231842 has z=.9812686796343±3e−8, ξ=−18.92229356598±1.5e−5. Its actual δ_c bracket, normalized Θ/v, and t follow by the below exact arithmetic, separate from angular existence. The sign bounds C_hat,d<0 used in the earlier AGM threshold proof also hold for η∈[.231,.232], d∈(0,.05]: B>1.5, B_d<−4.8, A_d<1.4, and m≥1/2. C_hat,η>1 verified on the hull. No global bridge beyond these η cells follows.
```python
from fractions import Fraction as F
from math import isqrt
B=2**220
def fx(a):
 a=F(a)*B;return a.__floor__(),a.__ceil__()
def fadd(x,y):return x[0]+y[0],x[1]+y[1]
def sub(x,y):return x[0]-y[1],x[1]-y[0]
def fmul(x,y):
 z=[a*b for a in x for b in y];return min(z)//B,-(-max(z)//B)
def sq(x):
 assert x[0]>=0;return fmul(x,x)
def fsqrt(x):
 assert x[0]>=0;a=isqrt(x[0]*B);b=isqrt(x[1]*B);return a,b+(b*b!=x[1]*B)
def fdivide(x,q):
 a,b=F(x[0])/q,F(x[1])/q;return a.__floor__(),b.__ceil__()
def mean(q):
 a,b,T=fx(1),fsqrt(fx(1-q)),fx(q)
 for j in range(1,17):
  c=fdivide(sub(a,b),2)
  if c[1]<8: c=(0,max(c[1],0)); break
  c=(max(0,c[0]),max(0,c[1]))
  T=fadd(T,fmul(fx(2**j),sq(c)))
  a,b=fdivide(fadd(a,b),2),fsqrt(fmul(a,b))
 else:
  j+=1;c=fdivide(sub(a,b),2);c=(max(c[0],0),max(c[1],0))
 return fdivide((T[0],T[1]+fmul(fx(2**(j+1)),sq(c))[1]),2*q)
def residual(d,eta):
 q=(2-d)*(1-eta*d)/2
 A=-4*d*eta**2+6*d*eta-10*eta+1
 L=-6*d**3*eta**2+28*d**2*eta**2+5*d**2*eta-34*d*eta**2-19*d*eta+d+12*eta**2+14*eta-2
 return fadd(fx(A),fmul(fx(L),mean(q)))

from fractions import Fraction as F
from math import comb,isqrt
class I:
 def __init__(s,a,b=None):
  Q=2**260
  s.a,s.b=F((F(a)*Q).__floor__(),Q),F((F(a if b is None else b)*Q).__ceil__(),Q)
 def __add__(s,t):
  if not isinstance(t,I):t=I(t)
  return I(s.a+t.a,s.b+t.b)
 __radd__=__add__
 def __neg__(s):return I(-s.b,-s.a)
 def __sub__(s,t):return s+-t
 def __rsub__(s,t):return -s+t
 def __mul__(s,t):
  if not isinstance(t,I):t=I(t)
  A=[s.a*t.a,s.a*t.b,s.b*t.a,s.b*t.b];return I(min(A),max(A))
 __rmul__=__mul__
 def __truediv__(s,t):
  if not isinstance(t,I):t=I(t)
  assert t.a>0
  return s*I(1/t.b,1/t.a)
 def __rtruediv__(s,t):return I(t)/s
 def __pow__(s,n):
  assert n>=0
  return I(1) if n==0 else s*s**(n-1)
 def sqrt(s):
  assert s.a>0
  S=10**80
  return I(F(isqrt((s.a*S*S).__floor__()),S),F(isqrt((s.b*S*S).__floor__())+1,S))
def artanh(q):
 assert 0<=q<F(1,10)
 N=11
 B=sum(q**(2*j+1)/F(2*j+1) for j in range(N))
 return I(B,B+q**(2*N+1)/(F(2*N+1)*(1-q*q)))
def log(Q):
 assert Q.a>=1 and Q.b<F(11,9)
 return 2*I(artanh((Q.a-1)/(Q.a+1)).a,artanh((Q.b-1)/(Q.b+1)).b)
def atan(q):
 B=sum((-1)**j*q**(2*j+1)/F(2*j+1) for j in range(24))
 return I(B,B+q**49/49)
PI=16*atan(F(1,5))-4*atan(F(1,239));G=PI.sqrt()/2



from math import factorial
def metric(q):
 a,b=fx(1),fsqrt(fx(1-q))
 for j in range(16):a,b=fdivide(fadd(a,b),2),fsqrt(fmul(a,b))
 return I(F(b[0],B),F(a[1],B))
def mDD(q):
 assert 0<q.a<=q.b<1
 ml,mh=mean(q.a)[0],mean(q.b)[1]
 return I(F(ml,B),F(mh,B)),1/I(metric(q.b).a,metric(q.a).b)
def rs(d,e):
 q=(2-d)*(1-e*d)/2; gm=F(1,2)+e-e*d/2
 m,D=mDD(q)
 A,Bb=-4*d*e**2+6*d*e-10*e+1,-6*d**3*e**2+28*d**2*e**2+5*d**2*e-34*d*e**2-19*d*e+d+12*e**2+14*e-2
 Ad=-4*e**2+6*e
 Bd=-18*d**2*e**2+56*d*e**2+10*d*e-34*e**2-19*e+1
 qd=-(1+2*e)/2+e*d
 mn=(1-m)**2-(1-q)*m**2
 cd=d*(Ad+Bd*m)+Bb*mn*qd/(2*q*gm)
 Ae=-8*d*e+6*d-10
 Be=-12*d**3*e+56*d**2*e+5*d**2-68*d*e-19*d+24*e+14
 ce=Ae+Be*m-Bb*mn*(2-d)/(4*q*gm)
 return q,m,D,gm,cd,ce

d0=1-(I(F('.9812686796343'))+I('-.00000003','.00000003')); eta=I('.231842'); ep=eta-F(1,6)
S=I(F('18.92229356598'))+I('-.000015','.000015')
def root_dc(e):
 l,h=F('.001'),F('.05')
 assert residual(l,e)[0]>0 and residual(h,e)[1]<0
 for j in range(80):
  m=(l+h)/2;lo,hi=residual(m,e)
  assert lo>0 or hi<0
  if lo>0:l=m
  else:h=m
 return I(l,h)
DC=I(root_dc(eta.a).a,root_dc(eta.b).b)
assert rs(DC,eta)[5].a>1
assert eta.a>F('.231') and eta.b<F('.232')
assert residual(DC.a,eta.a)[0]>0 and residual(DC.b,eta.b)[1]<0
tau=DC/ep*(DC/ep).sqrt()
Theta=log(d0/DC)/tau
v=(ep/(d0*S)).sqrt()
for n,Q in [('dc',DC),('eps',ep),('tau',tau),('Theta',Theta),('v',v),('d/eps2',d0/ep**2)]:
 print(n,(Q.a*10**12).__floor__(),(Q.b*10**12).__ceil__())
t=(1-eta*d0)/(1+eta*d0)
print('t exact', (t.a*10**12).__floor__(),(t.b*10**12).__ceil__())
```

## Final accepted author receipts
Old-side fixed .233442 seam replay EXIT0 independently. Both new recentered positive-series angular groups EXIT0; all ten exact closed cells and eleven interface boxes proved. The two groups give the same midpoint common box at η=.232642, z=.9807617665403±3e−8, ξ=−18.62616672898±1.5e−5; this gives exact common root independently inside both band tubes. The final eta=.231842 seam is indeed accepted. Physical t∈[.991352127770,.991352155352], Θ∈[.122184950568,.122206319733], v∈[.428815057366,.428816084085] by separate exact actual-threshold AGM arithmetic. This advances the finite-side certified continuum by Δη=.0016, crossing η=.232; still no physical overlap with the deep branch (remaining η gap .027675333333…). Independent Legendre/AGM exact moment variant has already reproduced early boxes against the original series, but the verdict here uses the fully completed original two groups.
