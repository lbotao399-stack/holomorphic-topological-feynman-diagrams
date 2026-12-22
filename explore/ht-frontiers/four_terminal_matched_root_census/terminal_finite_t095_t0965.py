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
GROUP=int(sys.argv[2]); assert 0<=GROUP<4
centers=[["0.9250460300","0.4876716374","-9.7338365400"],["0.9292093000","0.4886540522","-9.9545590200"],["0.9335550950","0.4896327065","-10.2075800050"],["0.9381001400","0.4906076219","-10.5022561350"]]
domains=[["0.9228070700","0.9272849900","0.4871784872","0.4881647876","-9.9070972900","-9.5605757900"],["0.9268829900","0.9315356100","0.4881627876","0.4891453167","-10.1420227500","-9.7670952900"],["0.9311336100","0.9359765800","0.4891433167","0.4901220962","-10.4131392600","-10.0020207500"],["0.9355745800","0.9406257000","0.4901200962","0.4910951476","-10.7313750100","-10.2731372600"]]
zc,kc,vc=map(F,centers[GROUP]);q0=(1+zc)*kc
za,zb,ka,kb,va,vb=map(F,domains[GROUP])
A=18;B=14;N=950;J=115
alpha=F(3,2)
mu=[F(comb(2*j,j),4**j) for j in range(N+J+A+B+15)]
@lru_cache(None)
def C(n,alpha):
 return F(1) if n==0 else C(n-1,alpha)*F(alpha+n-1,n)
Q=I(q0)
@lru_cache(None)
def coeff(a,n):return C(n,alpha+a)
@lru_cache(None)
def wm(a,i):
 cc=[I(coeff(a,n)*mu[n+i]) for n in range(N+1)]
 a0,a1=h(cc,Q);rho=F(197,200)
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
 T=I(F(30**(a+2))*abs(vc)**(J+1)/factorial(J+1))[1]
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
assert 1-q0>F(1,30)
def W(p):return [120,4000][p]
assert (1-q0-qrad)**3>F(1,W(0)**2)
assert (1-q0-qrad)**5>(alpha/W(1))**2
def rem(a,p):
 rho=F(1,5); assert r*F(alpha+A+1,A+2)*F(A+2,A+1)<rho
 T=C(A+1,alpha)*F(factorial(A+1),factorial(A+1-p))*r**(A+1-p)*30**(2+p)/(1-rho)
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






slabs=[["0.95000","0.95125","-9.76664125","-9.56057679","0.92280807","0.92454819","0.0992351","0.1013065","0.1002602","-0.01005080"],["0.95125","0.95250","-9.83541278","-9.62664125","0.92414819","0.92590666","0.0986081","0.1006803","0.0996335","-0.00992462"],["0.95250","0.95375","-9.90709629","-9.69541278","0.92550666","0.92728399","0.0979614","0.1000352","0.0989876","-0.00979546"],["0.95375","0.95500","-9.98191945","-9.76709629","0.92688399","0.92868072","0.0972940","0.0993701","0.0983213","-0.00966317"],["0.95500","0.95625","-10.06013320","-9.84191945","0.92828072","0.93009740","0.0966045","0.0986838","0.0976333","-0.00952759"],["0.95625","0.95750","-10.14202175","-9.92013320","0.92969740","0.93153461","0.0958915","0.0979750","0.0969222","-0.00938854"],["0.95750","0.95875","-10.22788926","-10.00202175","0.93113461","0.93299295","0.0951535","0.0972420","0.0961866","-0.00924582"],["0.95875","0.96000","-10.31816560","-10.08788926","0.93259295","0.93447306","0.0943880","0.0964836","0.0954244","-0.00909918"],["0.96000","0.96125","-10.41313826","-10.17816560","0.93407306","0.93597558","0.0935942","0.0956971","0.0946341","-0.00894841"],["0.96125","0.96250","-10.51331433","-10.27313826","0.93557558","0.93750121","0.0927694","0.0948816","0.0938138","-0.00879333"],["0.96250","0.96375","-10.61919660","-10.37331433","0.93710121","0.93905067","0.0919115","0.0940346","0.0929610","-0.00863363"],["0.96375","0.96500","-10.73137401","-10.47919660","0.93865067","0.94062470","0.0910177","0.0931537","0.0920735","-0.00846902"]]
def norm(a):return F(max(abs(a[0]),abs(a[1])),S)
def center(a):return F(sum(a),2*S)
def rawjac(X):
 return [[enclosure(2,X),enclosure(1,X)],[enclosure(4,X),enclosure(6,X)]]
def seam(t,z,x,neighbor):
 sz,sx=F('.000005'),F('.0005')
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
 if t==F('.95'):
  assert ZZ[0]<F('.9230080672')<F('.9230080673')<ZZ[1]
  assert XX[0]<F('-9.6305767951')<F('-9.6305767950')<XX[1]
 print('seam',t,float(r),float(alpha),flush=True)
for ix,row in enumerate(slabs[GROUP*3:GROUP*3+3],GROUP*3):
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
 if ix==0:seam(t0,F('.92300806725'),F('-9.63057679505'),[row])
 if ix<len(slabs)-1:
  prev,nxt=slabs[ix:ix+2]
  xs=(v0+F(nxt[3]))/2;zs=(z1+F(nxt[4]))/2
  seam(t1,zs,xs,[prev,nxt])
 else:
  seam(t1,F('.94042469763'),F('-10.6613740092'),[row])
print('PASS exact finite arm angular group',GROUP)
