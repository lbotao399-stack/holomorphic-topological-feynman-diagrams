# Quartic correlated predictor accepts exact η=.234002 endpoint
Independent directed standalone replay EXIT0. This preserves the earlier t=.9905 finite minimum and continues it over η∈[.234002,.234412]. Initial tube covers actual old (η,z,ξ) root enclosure. Then one wider exact η cell [.234002,.234402] is validated, with shared fixed η=.234402 contraction contained in both real moving tubes. All test assertions run. No overlap with the deep branch max η=.204166666… (gap at least .0298353333 in η), no global classification, and no claims from other proposed wider cells.

The only conceptual repair is allowing total degree four instead of degree two in every correlated angular Taylor model, preserving the exact k=(1−η+ηz)/2 substitution and coefficient/error propagation in the previous model proof. The width .0004 quadratic model hit contraction nonpass (row norm diagnostic ~3.15291). In the quartic model, the wider cell diagnostics are centre residual ~.208748 and derivative row sum ~.461803 in the controlling row (exact inequality sum<1), and the other row is much smaller. Shared seam diagnostic sum ~.0001796. Exact decisions use dyadic/rational arithmetic; float diagnostic displays are not the certificates.

## Replay
Invoke pinned scaled_u.json, group 0, count 1. Preserve localized angular centers/domains and exact rational radii.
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
GROUP=int(sys.argv[2]); assert GROUP==0
centers=[['.98015','.49770','-18.29']]
domains=[['.97930','.98100','.49748','.49788','-18.72','-17.9']]
zc,kc,vc=map(F,centers[GROUP]);q0=(1+zc)*kc
za,zb,ka,kb,va,vb=map(F,domains[GROUP])
A=29;B=26;N=4900;J=190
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
LMI=[p for p in product(range(5),repeat=3) if sum(p)<=4]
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
 for it in range(4):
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
  print('center model residual split',i,float(F(U[1],S)),float(F(UE,S)),flush=True)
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
v0=F('.979639360970563');x0=F('-18.01927287896721')
if len(sys.argv)==3:
 A=prove((F('.234402'),F('.234412')),v0,x0,(F('.000004'),F('.002')),0)
 # Finite checkpoint's entire exact parameter/root box is inside this first moving tube.
 etaold=(F('.234404856924'),F('.234408541001'))
 assert contains((F('.234402'),F('.234412')),etaold)
 pp=A
 for w,a,r,s in [(pp[1],pp[3],pp[5][0],(v0-F('.00000016'),v0+F('.00000016'))),(pp[2],pp[4],pp[5][1],(x0-F('.00004'),x0+F('.00004')))]:
  p=linrange(w,a,pp[0],etaold)
  assert p[1]-r<=s[0] and s[1]<=p[0]+r,(p,s,r)
 print('PASS entire exact old .9905 fold within predictor tube at its true eta',flush=True)

def pb(T,e):
 e0,z,x,az,ax,R,_=T
 return z+az*(e-e0),x+ax*(e-e0)
def glue(T1,T2,e):
 A=pb(T1,e);B=pb(T2,e)
 rr=(F('.00000003'),F('.000015'))
 C=prove((e,e),(A[0]+B[0])/2,(A[1]+B[1])/2,rr,0)
 da,db=pb(C,e)
 for (z,x), T in [(A,T1),(B,T2)]:
  R=T[5]
  assert abs(z-da)+rr[0] < R[0] and abs(x-db)+rr[1] <R[1],(e,z,x,da,db,R)
 print('PASS shared exact eta seam',e,flush=True)
if len(sys.argv)>3:
 A=prove((F('.234402'),F('.234412')),v0,x0,(F('.000004'),F('.002')),0)
 etaold=(F('.234404856924'),F('.234408541001'))
 for w,a,r,s in [(A[1],A[3],A[5][0],(v0-F('.00000016'),v0+F('.00000016'))),(A[2],A[4],A[5][1],(x0-F('.00004'),x0+F('.00004')))]:
  p=linrange(w,a,A[0],etaold)
  assert p[1]-r<=s[0] and s[1]<=p[0]+r
 print('PASS entire old .9905 facet matches eta tube',flush=True)
 for j in range(int(sys.argv[3])):
  ehi=F('.234402')-j*F('.000400'); elo=ehi-F('.000400')
  m=(ehi+elo)/2;z,x=pb(A,m)
  B=prove((elo,ehi),z,x,(F('.000004'),F('.0018')),0)
  glue(A,B,ehi)
  A=B
```

## Entire accepted wider tube lies in the normalized Watson coordinate box (independent arithmetic replay EXIT0)
For exact .0004 slab, same compiled angular tensor, rational midpoint and pt routine choose z_m=1959539642823/2000000000000, ξ_m=−226082547537273/12500000000000, a_z=−63717153789529/10^14, a_ξ=6616238566390373/(2·10^13), unchanged by the downstream model degree. These are the deterministic predictor values in the earlier quadratic nonpass receipt; a cold checker can assert them before entering model contraction. Use precisely the accepted radii 4·10^-6 and .0018. Divide η∈[.234002,.234402] into twenty width-.00002 rational arithmetic cells (no angular re-computation), evaluate each predictor interval, and enclose the true δ_c(η) using exact AGM endpoint bisections and verified C_hat,η>1 on each hull. The strict C_hat,d<0 proof applies for η∈[.234,.235], d∈(0,.05] by the same elementary bounds as before. Then the *entire* wider moving tube maps into Θ∈[.117788475710,.128452907919], v∈[.429358544583,.429894469920], strictly inside the same normalized rectangle as the deep tube. At the new exact η endpoint .234002 specifically, the physical t∈[.990634030309,.990637739364]. This certifies an actual common coordinate corridor for a nonzero validated slice, not overlap in η with the deep branch.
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

def root_dc(e):
 l,h=F('.001'),F('.05')
 assert residual(l,e)[0]>0 and residual(h,e)[1]<0
 for j in range(80):
  m=(l+h)/2;lo,hi=residual(m,e)
  assert lo>0 or hi<0
  if lo>0:l=m
  else:h=m
 return I(l,h)

from functools import lru_cache
root_dc=lru_cache(None)(root_dc)
def result(v,s,eta):
 DK=I(root_dc(eta.a).a,root_dc(eta.b).b)
 assert rs(DK,eta)[5].a>1
 eps=eta-F(1,6);dr=1-v
 T=(DK/eps)*(DK/eps).sqrt()
 return log(dr/DK)/T,(eps/(dr*(-s))).sqrt(),(1-eta*dr)/(1+eta*dr)
def out(l,r):
 return I(min(u.a for u in l),max(u.b for u in r))
ez=F(1959539642823,2000000000000);xx=-F(226082547537273,12500000000000)
az=-F(63717153789529,10**14);ax=F(6616238566390373,2*10**13)
e0=F('.234202');A=[]
for j in range(20):
 e=F('.234002')+j*F('.00002');E=I(e,e+F('.00002'))
 z=ez+az*(E-e0)+I('-.000004','.000004');x=xx+ax*(E-e0)+I('-.0018','.0018')
 H,V,T=result(z,x,E)
 assert H.a>F('.08') and H.b<F('.17') and V.a>F('.36') and V.b<F('.45')
 A.append((H,V,T))
for i,n in enumerate(('Theta','v','physical t')):
 R=out([a[i] for a in A],[a[i] for a in A]);print(n,(R.a*10**12).__floor__(),(R.b*10**12).__ceil__())
e=I('.234002');z=ez+az*(e-e0)+I('-.000004','.000004');x=xx+ax*(e-e0)+I('-.0018','.0018')
for n,R in zip(('Theta','v','physical t'),result(z,x,e)):print('end',n,(R.a*10**12).__floor__(),(R.b*10**12).__ceil__())
print('PASS entire wide certified moving tube lies inside actual normalized Watson coordinate rectangle')
```
