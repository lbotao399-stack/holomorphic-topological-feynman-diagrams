from pathlib import Path
import sys,json,hashlib
from math import comb,factorial
from fractions import Fraction as F
from functools import lru_cache
from collections import defaultdict
S=2**160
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
GROUP=int(sys.argv[2]); assert 0<=GROUP<5
centers=[["0.9706136550","0.4963484949","-14.7375112200"],["0.9723526850","0.4966020320","-15.2161798150"],["0.9741237300","0.4968553141","-15.7652485450"],["0.9759282350","0.4971083414","-16.4020082650"],["0.9777678000","0.4973611143","-17.1501221200"]]
domains=[["0.9696509700","0.9715763400","0.4962206625","0.4964763273","-15.0160976300","-14.4589248100"],["0.9713743400","0.9733310300","0.4964743273","0.4967297368","-15.5262640000","-14.9060956300"],["0.9731290300","0.9751184300","0.4967277368","0.4969828913","-16.1142350900","-15.4162620000"],["0.9749164300","0.9769400400","0.4969808913","0.4972357914","-16.7997834400","-16.0042330900"],["0.9767380400","0.9787975600","0.4972337914","0.4974884372","-17.6104628000","-16.6897814400"]]
zc,kc,vc=map(F,centers[GROUP]);q0=(1+zc)*kc
za,zb,ka,kb,va,vb=map(F,domains[GROUP])
A=24;B=22;N=3200+GROUP*160;J=180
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
 rho=F(199,200)
 for n in range(N+1):
  l+=lo;h0+=hi
  x=p*(2*n+3+2*a)*(2*(n+i)+1)
  y=d*4*(n+1)*(n+i+1)
  lo=lo*x//y; hi=-(-hi*x//y)
 assert q0*F(alpha+a+N+1,N+2)<rho
 return l,h0+200*hi
EP=[I(vc**m/factorial(m)) for m in range(J+1)]
@lru_cache(None)
def kernel(a,b,i,j):
 # the b added powers are from (xs)^b, and a from q derivative.
 R=(0,0)
 for m,f in enumerate(EP):
  R=add(R,div(mul(f,wm(a,i+a+b+m)),j+b+m+1))
 # |d^J exp at negative argument|<=1; angular weight <=3^(a+2).
 T=I(F(80**(a+2))*abs(vc)**(J+1)/factorial(J+1))[1]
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
assert 1-q0>F(1,80)
def W(p):return [800,80000][p]
assert (1-q0-qrad)**3>F(1,W(0)**2)
assert (1-q0-qrad)**5>(alpha/W(1))**2
def rem(a,p):
 rho=F(1,5); assert r*F(alpha+A+1,A+2)*F(A+2,A+1)<rho
 T=C(A+1,alpha)*F(factorial(A+1),factorial(A+1-p))*r**(A+1-p)*80**(2+p)/(1-rho)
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






slabs=[["0.98500","0.98550","-14.78540012","-14.45892581","0.96965197","0.97070982","0.0669565","0.0684510","0.0676955","-0.00457720"],["0.98550","0.98600","-15.01609663","-14.67540012","0.97050982","0.97157534","0.0659516","0.0674657","0.0667001","-0.00444367"],["0.98600","0.98650","-15.26247174","-14.90609663","0.97137534","0.97244869","0.0649104","0.0664457","0.0656691","-0.00430746"],["0.98650","0.98700","-15.52626300","-15.15247174","0.97224869","0.97333003","0.0638308","0.0653892","0.0646006","-0.00416852"],["0.98700","0.98750","-15.80940259","-15.41626300","0.97313003","0.97421955","0.0627105","0.0642938","0.0634923","-0.00402681"],["0.98750","0.98800","-16.11423409","-15.69940259","0.97401955","0.97511743","0.0615467","0.0631575","0.0623418","-0.00388229"],["0.98800","0.98850","-16.44327025","-16.00423409","0.97491743","0.97602386","0.0603374","0.0619774","0.0611464","-0.00373494"],["0.98850","0.98900","-16.79978244","-16.33327025","0.97582386","0.97693904","0.0590787","0.0607514","0.0599034","-0.00358474"],["0.98900","0.98950","-17.18739996","-16.68978244","0.97673904","0.97786320","0.0577678","0.0594758","0.0586093","-0.00343164"],["0.98950","0.99000","-17.61046180","-17.07739996","0.97766320","0.97879656","0.0564009","0.0581475","0.0572609","-0.00327565"]]
pts=[["0.96975197033","-14.5139258050"],["0.97060981889","-14.7304001201"],["0.97147533774","-14.9610966267"],["0.97234868679","-15.2074717395"],["0.97323003379","-15.4712630001"],["0.97411955381","-15.7544025921"],["0.97501743157","-16.0592340923"],["0.97592386013","-16.3882702486"],["0.97683904464","-16.7447824365"],["0.97776320107","-17.1323999602"],["0.97869655836","-17.5554617962"]]
def norm(a):return F(max(abs(a[0]),abs(a[1])),S)
def center(a):return F(sum(a),2*S)
def rawjac(X):
 return [[enclosure(2,X),enclosure(1,X)],[enclosure(4,X),enclosure(6,X)]]
def seam(t,z,x,neighbor):
 from_old=t==F('.985')
 sz,sx=(F('.000005'),F('.0005')) if from_old else (F('.000001'),F('.00015'))
 ZZ=(z-sz,z+sz);XX=(x-sx,x+sx);k=t/(1+t)
 X=[ZZ,(k,k),XX];P0=[(z,z),(k,k),(x,x)]
 for row in neighbor:
  a,b,vl,vh,zl,zh,L0,L1,l,s=map(F,row)
  assert a<=t<=b and zl<ZZ[0]<=ZZ[1]<zh and vl<XX[0]<=XX[1]<vh
 J=rawjac(P0);Jac=[[center(J[i][j])*[sz,sx][j] for j in range(2)] for i in range(2)]
 a,b=Jac[0];c,d=Jac[1];den=a*d-b*c
 R=[[d/den,-b/den],[-c/den,a/den]]
 V=[enclosure(0,P0),enclosure(1,P0)]
 K=rawjac(X)
 r=max(norm(add(mul(I(R[i][0]),V[0]),mul(I(R[i][1]),V[1]))) for i in range(2))
 alpha=max(sum(norm(add(I(i==j),neg(add(mul(I(R[i][0]*[sz,sx][j]),K[0][j]),mul(I(R[i][1]*[sz,sx][j]),K[1][j]))))) for j in range(2)) for i in range(2))
 assert r+alpha<1,(t,float(r),float(alpha))
 if t==F('.985'):
  assert ZZ[0]==F('.96974697030')<F('.96975697030')==ZZ[1]
  assert XX[0]==F('-14.5144244246')<F('-14.5134244246')==XX[1]
 print('seam',t,float(r),float(alpha),flush=True)
for ix,row in enumerate(slabs[GROUP*2:GROUP*2+2],GROUP*2):
 t0,t1,v0,v1,z0,z1,a,b,LAM,SIG=map(F,row)
 k0,k1=t0/(1+t0),t1/(1+t1);Z=(z0,z1);K=(k0,k1);V=(v0,v1)
 assert za<=z0<z1<=zb and ka<=k0<k1<=kb and va<=v0<v1<=vb
 print('slab t',t0,t1,flush=True)
 cert('minus Hz',[Z,K,V])
 Pv=diff(P,2);Pvv=diff(Pv,2)
 RR=dict(Pvv); RZ=dict(diff(Pv,0))
 for ident,c in Pv.items():acc(RR,ident,neg(mul(I(LAM),c)))
 for ident,c in P.items():acc(RR,ident,mul(I(SIG),c))
 for ident,c in diff(P,0).items():acc(RZ,ident,neg(mul(I(LAM),c)))
 PP[10:]=[prep(RR),prep(RZ)];EB[10:]=[I(E[6]+abs(LAM)*E[1]+abs(SIG)*E[0])[1],I(E[4]+abs(LAM)*E[2])[1]]
 cert('minus J conditional',[Z,K,V])
 cert('H',[(z0,z0),K,V]);cert('minus H',[(z1,z1),K,V])
 for v,l,mode in [(v0,a,'upper -R'),(v1,b,'lower R')]:
  RP=dict(diff(P,2))
  for (i,j,n),x in P.items():acc(RP,(i,j,n),neg(mul(I(l),x)))
  PP[10:]=[prep(RP)]; EB[10:]=[I(E[1]+abs(l)*E[0])[1]]
  cert(mode,[Z,K,(v,v)])
 if ix==0:seam(t0,F('.96975197030'),F('-14.5139244246'),[row])
 if ix<len(slabs)-1:
  prev,nxt=slabs[ix:ix+2]
  zs,xs=map(F,pts[ix+1])
  seam(t1,zs,xs,[prev,nxt])
 else:
  seam(t1,*map(F,pts[ix+1]),[row])
print('PASS exact finite arm angular group',GROUP)
