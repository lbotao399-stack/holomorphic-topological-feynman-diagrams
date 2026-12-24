# Correlated quadratic Taylor models for the fixed-η finite-fold predictor
The key check and shared starting seam both passed an independent cold replay. The old independent interval model rejected [.234362,.234402] (r+α≈5.5673). The new correlated model passed the same physical η slab (r+α<.0441, with updated projection radii), and independently glued its upper η node .234402 to the exact initial predictor box that contains the previously established t=.9905 root. Additional exact cells/seams listed in receipts below. No actual deep branch overlap yet.

The fixed-η predictor uses k=(1−η+ηz)/2 and F=(H,Hξ), as in the earlier note. In scaled coordinates s∈[−1,1] for η and correction variables u,v∈[−1,1], substitute z=z_m+a_z h s+r_z u, ξ=ξ_m+a_ξ h s+r_ξ v. k is an exact degree-2 polynomial in s,u,v. The original directed shifted angular polynomial is evaluated by polynomial Horner in these **correlated** inputs, rather than interval evaluation in the independent bounding rectangle. Work with total-degree-two Taylor models: the retained coefficients are outward dyadic intervals; a separate nonnegative dyadic radius bounds all omitted terms for |s|,|u|,|v|≤1. Multiply models by summing interval products, placing every term of order>2 into the absolute remainder and accounting for cross terms between the previous remainder and the retained polynomial via sums of coefficient suprema. Uniform angular truncation error (already proved by q/moment Taylor arithmetic) is appended separately after each projected polynomial. This is an enclosure of the exact analytic function, not a formal small-variable truncation.

For self-mapping center residual use preconditioned R F at u=v=0. For row Jacobian use I−R F_w D and multiply the remaining variable η term (η−η_m)F_k/2 as another Taylor model, retaining exact sign and a scaled analytic error. Each row's sup residual plus absolute derivative row sum <1 proves existence and unique exact root in its moving box; additional strict negative H_z+η H_k/2 (using simple interval evaluation) and exact neighboring seam contractions preserve initial strict minimum orientation. This is a local fold continuation theorem and makes no assertion about other roots outside these boxes. Exact opposite η orientation not assumed from numerical center proposals.

## Standalone replay
Call with immutable scaled_u.json, group 0, count of η cells of width .00004 below η=.234402. Completion receipts below distinguish accepted clean prefixes.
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
centers=[['.97970','.49762','-18.06']]
domains=[['.97930','.98000','.49755','.49770','-18.30','-17.90']]
zc,kc,vc=map(F,centers[GROUP]);q0=(1+zc)*kc
za,zb,ka,kb,va,vb=map(F,domains[GROUP])
A=26;B=25;N=4400;J=190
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
  ehi=F('.234402')-j*F('.000040'); elo=ehi-F('.000040')
  m=(ehi+elo)/2;z,x=pb(A,m)
  B=prove((elo,ehi),z,x,(F('.0000014'),F('.0010')),0)
  glue(A,B,ehi)
  A=B
```

## Accepted receipt
Input group 0 and count 3 EXIT0. Initial interval [.234402,.234412] passes old exact .9905-root identity check. Three adjacent .00004 intervals with exact nodes .234402, .234362, .234322, .234282 all complete, glued at exact rationals .234402, .234362, .234322. Strict contraction proofs have diagnostic max row bounds around .0441–.0445, and shared seam bounds .00025–.00027. Thus same physical terminal fold continues analytically over η∈[.234282,.234412] with exact old anchor. No other parameter ranges in this note are implied. These explicit intervals are common-coordinate physical continuations; they do not connect to the deep tube at η≤.2041667.
