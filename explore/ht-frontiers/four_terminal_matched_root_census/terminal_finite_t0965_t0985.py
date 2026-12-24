from pathlib import Path
import sys,json,hashlib
from math import comb,factorial
from fractions import Fraction as F
from functools import lru_cache
from collections import defaultdict
S=2**140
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
GROUP=int(sys.argv[2]); assert 0<=GROUP<8
centers=[["0.9420371900","0.4914174677","-10.7843014400"],["0.9453163450","0.4920632873","-11.0475826550"],["0.9487075850","0.4927074688","-11.3500381800"],["0.9522188900","0.4933500184","-11.7025202350"],["0.9558591900","0.4939909424","-12.1203898350"],["0.9596385500","0.4946302468","-12.6261287500"],["0.9635684750","0.4952679379","-13.2539862700"],["0.9676622950","0.4959040217","-14.0587870700"]]
domains=[["0.9402636900","0.9438106900","0.4910931476","0.4917417878","-10.9672854300","-10.6013174500"],["0.9434886900","0.9471440000","0.4917397878","0.4923867868","-11.2478818800","-10.8472834300"],["0.9468220000","0.9505931700","0.4923847868","0.4930301508","-11.5721964800","-11.1278798800"],["0.9502711700","0.9541666100","0.4930281508","0.4936718861","-11.9528459900","-11.4521944800"],["0.9538446100","0.9578737700","0.4936698861","0.4943119987","-12.4079356800","-11.8328439900"],["0.9575517700","0.9617253300","0.4943099987","0.4949504949","-12.9643238200","-12.2879336800"],["0.9614033300","0.9657336200","0.4949484949","0.4955873808","-13.6636507200","-12.8443218200"],["0.9654116200","0.9699129700","0.4955853808","0.4962226625","-14.5739254200","-13.5436487200"]]
zc,kc,vc=map(F,centers[GROUP]);q0=(1+zc)*kc
za,zb,ka,kb,va,vb=map(F,domains[GROUP])
A=22;B=20;N=1900+GROUP*90;J=160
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
 T=I(F(60**(a+2))*abs(vc)**(J+1)/factorial(J+1))[1]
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
assert 1-q0>F(1,60)
def W(p):return [400,30000][p]
assert (1-q0-qrad)**3>F(1,W(0)**2)
assert (1-q0-qrad)**5>(alpha/W(1))**2
def rem(a,p):
 rho=F(1,5); assert r*F(alpha+A+1,A+2)*F(A+2,A+1)<rho
 T=C(A+1,alpha)*F(factorial(A+1),factorial(A+1-p))*r**(A+1-p)*60**(2+p)/(1-rho)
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






slabs=[["0.96500","0.96625","-10.84043625","-10.60131845","0.94026469","0.94218409","0.0901671","0.0921518","0.0911488","-0.00829929"],["0.96625","0.96750","-10.96728443","-10.72043625","0.94186409","0.94380969","0.0891913","0.0911969","0.0901830","-0.00812392"],["0.96750","0.96875","-11.10275354","-10.84728443","0.94348969","0.94546235","0.0881700","0.0901993","0.0891732","-0.00794261"],["0.96875","0.97000","-11.24788088","-10.98275354","0.94514235","0.94714300","0.0870992","0.0891555","0.0881155","-0.00775497"],["0.97000","0.97125","-11.40388092","-11.12788088","0.94682300","0.94885260","0.0859744","0.0880614","0.0870055","-0.00756054"],["0.97125","0.97250","-11.57219548","-11.28388092","0.94853260","0.95059217","0.0847904","0.0869124","0.0858384","-0.00735883"],["0.97250","0.97375","-11.75450448","-11.45219548","0.95027217","0.95236280","0.0835417","0.0857033","0.0846088","-0.00714932"],["0.97375","0.97500","-11.95284499","-11.63450448","0.95204280","0.95416561","0.0822214","0.0844283","0.0833104","-0.00693144"],["0.97500","0.97625","-12.16966346","-11.83284499","0.95384561","0.95600184","0.0808222","0.0830808","0.0819361","-0.00670455"],["0.97625","0.97750","-12.40793468","-12.04966346","0.95568184","0.95787277","0.0793354","0.0816532","0.0804777","-0.00646797"],["0.97750","0.97875","-12.67128987","-12.28793468","0.95755277","0.95977977","0.0777513","0.0801367","0.0789261","-0.00622098"],["0.97875","0.98000","-12.96432282","-12.55128987","0.95945977","0.96172433","0.0760581","0.0785215","0.0772703","-0.00596274"],["0.98000","0.98125","-13.29269005","-12.84432282","0.96140433","0.96370804","0.0742427","0.0767957","0.0754977","-0.00569240"],["0.98125","0.98250","-13.66364972","-13.17269005","0.96338804","0.96573262","0.0722896","0.0749461","0.0735940","-0.00540908"],["0.98250","0.98375","-14.08661185","-13.54364972","0.96541262","0.96779991","0.0701806","0.0729572","0.0715421","-0.00511182"],["0.98375","0.98500","-14.57392442","-13.96661185","0.96747991","0.96991197","0.0678943","0.0708105","0.0693219","-0.00479965"]]
pts=[["0.94042469321","-10.6613184530"],["0.94202409132","-10.7804362481"],["0.94364968656","-10.9072844311"],["0.94530235021","-11.0427535407"],["0.94698299926","-11.1878808828"],["0.94869260015","-11.3438809199"],["0.95043217349","-11.5121954760"],["0.95220279721","-11.6945044756"],["0.95400561477","-11.8928449893"],["0.95584184003","-12.1096634595"],["0.95771276535","-12.3479346842"],["0.95961976997","-12.6112898727"],["0.96156433320","-12.9043228215"],["0.96354804303","-13.2326900526"],["0.96557261552","-13.6036497176"],["0.96763991342","-14.0266118456"],["0.96975197030","-14.5139244246"]]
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
 if t==F('.965'):
  assert ZZ[0]==F('.94041969763')<F('.94042969763')==ZZ[1]
  assert XX[0]==F('-10.6618740092')<F('-10.6608740092')==XX[1]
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
 if ix==0:seam(t0,F('.94042469763'),F('-10.6613740092'),[row])
 if ix<len(slabs)-1:
  prev,nxt=slabs[ix:ix+2]
  zs,xs=map(F,pts[ix+1])
  seam(t1,zs,xs,[prev,nxt])
 else:
  seam(t1,*map(F,pts[ix+1]),[row])
print('PASS exact finite arm angular group',GROUP)
