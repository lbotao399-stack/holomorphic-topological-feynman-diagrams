# Exact direct-angular identity with the deep Watson endpoint fold
The independent cold fixed-node angular proof passed at η=49/240 using the earlier immutable physical U, exact high-q AGM/Legendre base moments and direct correlated angular Taylor models. The fixed shared correction box is z=.9964265001933±8·10^-9, ξ=−59.72768118008±10^-5. The controlling Krawczyk row residual plus derivative norm is strict <1 (diagnostic .00180002). Then independent exact normalization with the actual δ_c and τ gives Θ∈[.118349665460,.118502665006], v∈[.419160551137,.419161559693], strictly inside the already certified deep physical rectangle Θ∈[.08,.17], v∈[.397,.439] at ε=.0375. Therefore this direct-angular fold is the *same physical root* as the deep fold by the latter's uniqueness. This is an actual exact shared-η identity at the deep endpoint, not an identification with the still-disconnected finite-side branch. Additional proposed direct far cells were not certified in this note.

## Replay fixed endpoint only
The following retains the observed angular setup and stops after the exact fixed-node contraction. Uses pinned scaled_u.json, group 0. Physical multiplicity and sign convention are those of earlier HT angular proofs.
```python
from pathlib import Path
import sys,json,hashlib
from math import comb,factorial
from fractions import Fraction as F
from functools import lru_cache
from collections import defaultdict
S=2**240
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
GROUP=int(sys.argv[2]); assert GROUP==0
centers=[["0.99636446720955","0.49962857688905","-58.95254862027500"]]
domains=[["0.99629443422580","0.99643450019330","0.49961594855003","0.49964120522807","-59.73668118008000","-58.16841606047000"]]
zc,kc,vc=map(F,centers[GROUP]);q0=(1+zc)*kc
za,zb,ka,kb,va,vb=map(F,domains[GROUP])
A=34;B=39;N=1;J=460
alpha=F(3,2)
mu=[F(comb(2*j,j),4**j) for j in range(N+J+A+B+15)]
@lru_cache(None)
def C(n,alpha):
 return F(1) if n==0 else C(n-1,alpha)*F(alpha+n-1,n)
Q=I(q0)

# Exact high-precision Legendre/AGM moment table. See mathematical note.
from math import isqrt
HB=2**1800
def high(q):
 q=F(q)*HB
 return q.__floor__(),q.__ceil__()
def hscale(X,c):
 c=F(c)
 p,q=X if c>=0 else tuple(reversed(X))
 return (p*c).__floor__(),(q*c).__ceil__()
def hadd(X,Y):return X[0]+Y[0],X[1]+Y[1]
def hsub(X,Y):return X[0]-Y[1],X[1]-Y[0]
def hmul(X,Y):
 B=[x*y for x in X for y in Y]
 return min(B)//HB,-(-max(B)//HB)
def hsqrt(X):
 assert X[0]>=0
 a,b=isqrt(X[0]*HB),isqrt(X[1]*HB)
 return a,b+(b*b!=X[1]*HB)
def hrec(X):
 assert X[0]>0
 return HB*HB//X[1],-(-(HB*HB)//X[0])
def cut(X):return max(0,X[0]),max(0,X[1])
def agm_moment_base():
 a,b=high(1),hsqrt(high(1-q0));F0=high(q0)
 for j in range(1,19):
  c=cut(hscale(hsub(a,b),F(1,2)))
  F0=hadd(F0,hscale(hmul(c,c),2**j))
  a,b=hscale(hadd(a,b),F(1,2)),hsqrt(hmul(a,b))
 j=19
 c=cut(hscale(hsub(a,b),F(1,2)))
 F0=(F0[0],F0[1]+hscale(hmul(c,c),2**(j+1))[1])
 D=hrec((b[0],a[1]))
 V=hmul(D,hsub(high(1),hscale(F0,F(1,2))))
 return D,V
IMAX=A+B+J+10
L={0:None,1:None};L[0],L[1]=agm_moment_base()
for r in range(1,IMAX+1):
 L[r+1]=hscale(hsub(hscale(L[r],2*r*(2-q0)),hscale(L[r-1],(2*r-1)*(1-q0))),F(1,2*r+1))
for r in range(0,-A-1,-1):
 L[r-1]=hscale(hsub(hscale(L[r],2*r*(2-q0)),hscale(L[r+1],2*r+1)),1/((2*r-1)*(1-q0)))
buf=[L[r] for r in range(-A-1,IMAX+1)]
STORE={}
invq=high(1/q0);power=high(1)
for i in range(IMAX+1):
 for a in range(A+1):
  q=hmul(power,buf[A-a])
  assert q[0]>0 and F(q[1]-q[0],HB)<F(1,10**100)
  STORE[a,i]=(q[0]*S//HB,-(-q[1]*S//HB))
 buf=[hsub(b,c) for b,c in zip(buf,buf[1:])]
 power=hmul(power,invq)
def wm(a,i):return STORE[a,i]

EP=[I(vc**m/factorial(m)) for m in range(J+1)]

BASEL=(1/(1-q0)).__ceil__()+2
@lru_cache(None)
def baseK(a,p,l):
 R=(0,0)
 for m,f in enumerate(EP):
  R=add(R,div(mul(f,wm(a,p+m)),l+m+1))
 T=I(F(BASEL**(a+2))*abs(vc)**(J+1)/factorial(J+1))[1]
 return add(R,(-T,T))
@lru_cache(None)
def kernel(a,b,i,j):
 return mul(baseK(a,i+a+b,j+b),I(C(a,alpha)/factorial(b)))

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
assert 1-q0>F(1,1000)
MAXL=(1/(1-q0-qrad)).__ceil__()+2
def W(p):return [MAXL**2,2*MAXL**3][p]
assert (1-q0-qrad)**3>F(1,W(0)**2)
assert (1-q0-qrad)**5>(alpha/W(1))**2
def rem(a,p):
 rho=F(1,5); assert r*F(alpha+A+1,A+2)*F(A+2,A+1)<rho
 T=C(A+1,alpha)*F(factorial(A+1),factorial(A+1-p))*r**(A+1-p)*BASEL**(2+p)/(1-rho)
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
LMI=[p for p in product(range(4),repeat=3) if sum(p)<=3]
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

def tcomp(A,z,x,e,az,ax,bz,bx,H,rz,rx):
 dz=ta(tv(az*H,(1,0,0)),ta(tv(bz*H**2,(2,0,0)),tv(rz,(0,1,0))))
 dx=ta(tv(ax*H,(1,0,0)),ta(tv(bx*H**2,(2,0,0)),tv(rx,(0,0,1))))
 zz=ta(tc(I(z-zc)),dz); xx=ta(tc(I(x-vc)),dx)
 eta0=tv(H,(1,0,0))
 kk=ta(tc(I(param(z,e)-kc)),ta(tm(tc(I(e/2)),dz),ta(tv((z-1)*H/2,(1,0,0)),tm(tv(H/2,(1,0,0)),dz))))
 Q,b=A
 zh=[]
 for K2 in Q:
  kz=[]
  for U2 in K2:
   kz.append(thorner([tc(c) for c in U2],xx))
  zh.append(thorner(kz,kk))
 return thorner(zh,zz),b
def signed_tm(P,E):
 low,hi=P[0].get(0,(0,0))
 R=sum(nb(c) for i,c in P[0].items() if i>0)+P[1]+E
 return low-R,hi+R
def quad_box(z,a,b,H):
 X={-H,H,F(0)}
 if b and -H<-a/(2*b)<H:X.add(-a/(2*b))
 Y=[z+a*y+b*y*y for y in X]
 return min(Y),max(Y)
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

 bz=bx=F(0)
 if H:
  fm=pt(z-az*H,x-ax*H,e0-H)[0]
  fp=pt(z+az*H,x+ax*H,e0+H)[0]
  bz,bx=[roundn(-w/(2*H**2),10**8) for w in mv(R0,[fm[j]+fp[j]-2*V[j] for j in range(2)])]
 ZZ=quad_box(z,az,bz,H);XX=quad_box(x,ax,bx,H)
 Zbig=(ZZ[0]-radii[0],ZZ[1]+radii[0]);Xbig=(XX[0]-radii[1],XX[1]+radii[1])
 E0=box(ZZ,XX,eall);E1=box(Zbig,Xbig,eall)
 R=[[roundn(w/radii[i],10**8) for w in q] for i,q in enumerate(R0)]
 bound=0
 dep = I(-H,H)
 for i,(r,s) in enumerate(R):

  gg=affine({0:r,1:s})
  U,UE=tcomp(gg,z,x,e0,az,ax,bz,bx,H,0,0)
  residual=tn(U,UE)
  alpha=0
  fk=affine({3:r,5:s})
  for j,RR in enumerate(radii):
   if j==0:
    J=affine({2:-RR*r,4:-RR*s,3:-RR*r*e0/2,5:-RR*s*e0/2},constant=F(i==j))
    M,ME=tcomp(J,z,x,e0,az,ax,bz,bx,H,*radii)
    FK,FKE=tcomp(fk,z,x,e0,az,ax,bz,bx,H,*radii)
    CC=tv(-RR*H/2,(1,0,0))
    M=ta(M,tm(CC,FK))
    ME+=I(F(RR*H,2)*F(FKE,S))[1]
   else:
    J=affine({1:-RR*r,6:-RR*s},constant=F(i==j))
    M,ME=tcomp(J,z,x,e0,az,ax,bz,bx,H,*radii)
   alpha+=tn(M,ME)
  print('predictor guard row',i,'residual',float(residual),'alpha',float(alpha),flush=True)
  bound=max(bound,residual+alpha)
 assert bound<1,(eall,float(bound),z,x,az,ax)
 print('PASS actual eta predictor tube',eall,'rplusalpha',float(bound),'center',z,x,flush=True)
 JZ=affine({2:F(1),3:e0/2})
 M,ME=tcomp(JZ,z,x,e0,az,ax,bz,bx,H,*radii)
 KK,KE=tcomp(affine({3:F(1)}),z,x,e0,az,ax,bz,bx,H,*radii)
 M=ta(M,tm(tv(H/2,(1,0,0)),KK))
 ME+=I(F(H,2)*F(KE,S))[1]
 assert signed_tm(M,ME)[1]<0
 return (e0,z,x,az,ax,bz,bx,radii,bound)


DATA=[["30673/150000","0.9963024342258","-58.17741606047"],["30661/150000","0.9963336311857","-58.55804072379"],["30649/150000","0.9963647081234","-58.94324430371"],["30637/150000","0.9963956646039","-59.33309968701"],["49/240","0.9964265001933","-59.72768118008"]]
rr=(F('.000000008'),F('.000010'))
def checkit(T,C,e):
 e0,z,x,az,ax,bz,bx,R,_=T
 assert C[0]==e and C[7]==rr
 h=e-e0
 assert abs(z+az*h+bz*h*h-C[1])+rr[0]<R[0]
 assert abs(x+ax*h+bx*h*h-C[2])+rr[1]<R[1]
def wall(j):
 e,z,x=map(F,DATA[j]);C=prove((e,e),z,x,rr,77)
 assert C[1]==z and C[2]==x
 print('EXACT COMMON BOUNDARY BOX',j,e,z,x,flush=True)
 return C
last=wall(len(DATA)-1)
```

## Independent true-threshold normalization, exact
```python
from math import factorial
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


EPS=F(3,80); ETA=F(1,6)+EPS
DC=I(F(356113676963491972215076520353562454,10**38),F(356113676963491972215076520892091499,10**38))
tau=DC/EPS*(DC/EPS).sqrt()

delta=1-(I('.9964265001933')+I('-.000000008','.000000008'))
S=I('59.72768118008')+I('-.000010','.000010')
Theta=log(delta/DC)/tau;v=(I(EPS)/(delta*S)).sqrt()
assert Theta.a>F('.08') and Theta.b<F('.17') and v.a>F('.397') and v.b<F('.439')
for j,R in [('theta',Theta),('v',v)]:
 print(j,(R.a*10**12).__floor__(),(R.b*10**12).__ceil__())
print('PASS fixed eta=49/240 proposed shared angular seam lies inside exact deep Watson uniqueness box')
```
