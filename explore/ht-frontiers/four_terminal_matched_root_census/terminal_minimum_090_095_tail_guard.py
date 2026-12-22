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
centers=[['.8848','.4754','-8.23'],['.8943','.4788','-8.513'],['.9048','.4822','-8.87'],['.9166','.48555','-9.34']]
domains=[['.87995344','.88980787','.4736','.4772','-8.4479317','-8.01867212'],['.88904787','.89979913','.4771','.4806','-8.78313866','-8.2680278'],['.89903913','.91089675','.4805','.4840','-9.21220122','-8.56748731'],['.91013675','.92338807','.4838','.4872','-9.79931933','-8.94030704']]
zc,kc,vc=map(F,centers[GROUP]);q0=(1+zc)*kc
za,zb,ka,kb,va,vb=map(F,domains[GROUP])
A=22;B=16;N=700;J=95
alpha=F(3,2)
mu=[F(comb(2*j,j),4**j) for j in range(N+J+A+B+15)]
@lru_cache(None)
def C(n,alpha):
 a=F(1)
 for j in range(n):a*=F(alpha+j,j+1)
 return a
Q=I(q0)
@lru_cache(None)
def wm(a,i):
 cc=[I(C(n,alpha+a)*mu[n+i]) for n in range(N+1)]
 a0,a1=h(cc,Q);rho=F(49,50)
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
 T=I(F(20**(a+2))*abs(vc)**(J+1)/factorial(J+1))[1]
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
assert 1-q0>F(1,20)
def W(p):return [90,2000][p]
assert (1-q0-qrad)**3>F(1,W(0)**2)
assert (1-q0-qrad)**5>(alpha/W(1))**2
def rem(a,p):
 rho=F(1,5); assert r*F(alpha+A+1,A+2)*F(A+2,A+1)<rho
 T=C(A+1,alpha)*F(factorial(A+1),factorial(A+1-p))*r**(A+1-p)*20**(2+p)/(1-rho)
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
class IR:
 def __init__(self,a,b=None):self.a,self.b=F(a),F(a if b is None else b)
 def __add__(s,t):
  if not isinstance(t,IR):t=IR(t)
  return IR(s.a+t.a,s.b+t.b)
 __radd__=__add__
 def __neg__(s):return IR(-s.b,-s.a)
 def __sub__(s,t):return s+-t
 def __rsub__(s,t):return -s+t
 def __mul__(s,t):
  if not isinstance(t,IR):t=IR(t)
  u=[s.a*t.a,s.a*t.b,s.b*t.a,s.b*t.b];return IR(min(u),max(u))
 __rmul__=__mul__
 def __truediv__(s,t):
  if not isinstance(t,IR): t=IR(t)
  assert t.a>0
  return s*IR(1/t.b,1/t.a)
mu=[F(comb(2*j,j)**2,16**j) for j in range(221)]
@lru_cache(None)
def m(q):
 D=N=0
 for j in range(220,-1,-1):
  D=q*D+mu[j];N=q*N+mu[j]*F(2*j+1,2*j+2)
 T=mu[-1]*q**221/(1-q)
 return N/(D+T),(N+T)/D
def full(z,k):
 Z=IR(*z);K=IR(*k);Q=(1+Z)*K;M=IR(m(Q.a)[0],m(Q.b)[1])
 Z2=Z*Z;Z3=Z2*Z;K2=K*K
 A=16*(Z-1)*K2+(24-12*Z-12*Z2)*K+7*Z2-7
 B=(24*Z3+40*Z2-16*Z)*K2+(-14*Z3-32*Z2-2*Z)*K+7*Z2+6*Z-1
 P=24*Z3+40*Z2-16*Z; R=-14*Z3-32*Z2-2*Z
 Mq=(1-2*M+Q*M*M)/(2*Q*(1-Q))
 Cz=16*K2-(12+24*Z)*K+14*Z+((72*Z2+80*Z-16)*K2+(-42*Z2-64*Z-2)*K+14*Z+6)*M+B*K*Mq
 Ck=4*(1-Z)*(6+3*Z-8*K)+(2*P*K+R)*M+B*(1+Z)*Mq
 return A+B*M,Cz,Ck
def C(z,k):
 _,Cz,Ck=full(z,k)
 zm,km=sum(z)/2,sum(k)/2
 return full((zm,zm),(km,km))[0]+Cz*IR(z[0]-zm,z[1]-zm)+Ck*IR(k[0]-km,k[1]-km)

def toI(x):return I(x.a,x.b)
def guard(mode,X):
 H=lambda n:enclosure(n,X)
 if mode=='minus coupled C and H':
  Z,K,V=X; zm,km,vm=[sum(a)/2 for a in X]
  C0=toI(full((zm,zm),(km,km))[0]); _,cz,ck=full(Z,K)
  Y=add(C0,mul(I(LAM),enclosure(0,[(zm,zm),(km,km),(vm,vm)])))
  for q,D,c in zip(X,[add(toI(cz),mul(I(LAM),H(2))),add(toI(ck),mul(I(LAM),H(3))),mul(I(LAM),H(1))],[zm,km,vm]):
   Y=add(Y,mul(D,I(q[0]-c,q[1]-c)))
  return add(neg(Y),I(-F(1,20000)))
 if mode=='Hz':return H(2)
 raise AssertionError(mode)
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
 ['.8 .8125 -7.0385448 -6.8182788 .8260407 .8328016 .1292238 .1330727',
  '.8125 .825 -7.157552 -6.921295 .8315016 .8385288 .1277237 .1317563'],
 ['.825 .8375 -7.2873842 -7.0323707 .8372288 .8445563 .1260942 .1303379',
  '.8375 .85 -7.4301478 -7.1528304 .8432563 .850925 .1243155 .1288043'],
 ['.85 .8625 -7.5886231 -7.28435 .849625 .857684 .1223616 .1271393',
  '.8625 .875 -7.7665808 -7.42909 .856384 .8648937 .1201986 .1253224'],
 ['.875 .8875 -7.969304 -7.5898978 .8635937 .8726288 .1177807 .1233275',
  '.8875 .9 -8.2044916 -7.7706213 .8713288 .8809834 .1150437 .1211204']]

slabs=[
 ['.9 .90625 -8.30470054 -8.01867212 .87995344 .88515938 .11406933 .11793325',
  '.90625 .9125 -8.4479317 -8.13811174 .88439938 .88980787 .11245983 .11653464'],
 ['.9125 .91875 -8.60629235 -8.2680278 .88904787 .89467977 .11071554 .11503653',
  '.91875 .925 -8.78313866 -8.41033337 .89391977 .89979913 .10881198 .11342398'],
 ['.925 .93125 -8.98300656 -8.56748731 .89903913 .9051939 .10671737 .11167837',
  '.93125 .9375 -9.21220122 -8.7427097 .9044339 .91089675 .10438947 .10977616'],
 ['.9375 .94375 -9.479785 -8.94030704 .91013675 .9169462 .10177079 .10768716',
  '.94375 .95 -9.79931933 -9.16617553 .9161862 .92338807 .0987807 .105372']]
coeff=[
 [['.1160','-.01338113','10.59654'],['.1145','-.01305185','10.65886']],
 [['.1129','-.0126986','10.72547'],['.1111','-.01231788','10.79768']],
 [['.1092','-.0119052','10.87730'],['.1071','-.01145564','10.96697']],
 [['.1047','-.01096144','11.07053'],['.1021','-.01041384','11.19386']]]

for ix,row in enumerate(slabs[GROUP]):
 t0,t1,v0,v1,z0,z1,_,_=map(F,row.split());k0,k1=t0/(1+t0),t1/(1+t1)
 PBOX=[(z0,z1),(k0,k1),(v0,v1)]
 LAM=F(coeff[GROUP][ix][2]);print(t0,t1,LAM,flush=True)
 cert('minus coupled C and H',PBOX)
print('PASS C+lambda H<-1/20000 on high-q boxes')
