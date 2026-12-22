from pathlib import Path
import sys,json,hashlib
from fractions import Fraction as F
from math import comb,factorial
from functools import lru_cache
from collections import defaultdict
S=2**64
def cert(t):
 t=F(t)*S;return (t.__floor__(),t.__ceil__())
def add(a,b):return a[0]+b[0],a[1]+b[1]
def neg(a):return -a[1],-a[0]
def mul(a,b):
 P=[a[i]*b[j] for i in range(2) for j in range(2)];return min(P)//S,-(-max(P)//S)
def h(A,x):
 a=(0,0)
 for c in reversed(A):a=add(mul(a,x),c)
 return a
def exact(a):return (a,a)
def diff(A):return [(i*a[0],i*a[1]) for i,a in enumerate(A) if i]
def inc(A,b):return (A[0]-b,A[1]+b)
raw=Path(sys.argv[1]).read_bytes()
assert hashlib.sha256(raw).hexdigest()=='c181f3112f6b8b165727214f51c9a0273bb06851f09cc71fb8117cb155aeb413'
U=json.loads(raw)
M=160; J=28; V=4
QMAX=F(53,64)
mu=[F(comb(2*j,j),4**j) for j in range(M+J+10)]
Cmu=[cert(a*a) for a in mu[:M+1]]; Nmu=[cert(a*a*F(2*j+1,2*j+2)) for j,a in enumerate(mu[:M+1])]
T=cert(QMAX**(M+1)/(1-QMAX))[1]
@lru_cache(None)
def m(q):
 d=h(Cmu,q);n=h(Nmu,q)
 return (n[0]*S//(d[1]+T),-(-(n[1]+T)*S//d[0]))
@lru_cache(None)
def bracket(z):
 a,b=0,S//2
 Z=exact(z)
 z2=mul(Z,Z);z3=mul(z2,Z)
 P=h([exact(0),exact(-16*S),exact(40*S),exact(24*S)],Z)
 R=h([exact(0),exact(-2*S),exact(-32*S),exact(-14*S)],Z)
 Ac=add(mul(exact(7*S),z2),exact(-7*S))
 Ap=add(exact(24*S),mul(exact(-12*S),add(Z,z2)))
 App=mul(exact(16*S),add(Z,exact(-S)))
 Bc=h([exact(-S),exact(6*S),exact(7*S)],Z)
 while b-a>2**38:
  k=(a+b)//2;K=exact(k);Q=mul(add(exact(S),Z),K)
  C=add(h([Ac,Ap,App],K),mul(h([Bc,R,P],K),m(Q)))
  if C[1]<0:a=k
  elif C[0]>0:b=k
  else:break
 return a,b
# each linear combination of U_j*x^i, angular moment index i
F0=defaultdict(F);D0=defaultdict(F);D4=defaultdict(F);F4=defaultdict(F)
for j,u in enumerate(U):
 for ((i,z,k),n,d) in u:
  c=F(n,d)
  if j==0:
   F0[i,z,k]+=c
   D0[i+1,z,k]+=c/2
   D0[i,z,k]-=c
  if j==1:D0[i,z,k]+=c/2
  for l in range(J+1):
   g=c*V**(j+l)/factorial(l);p=j+l
   F4[i+l,z,k]+=g/(p+1)
   D4[i+l+1,z,k]+=g/(p+2)
   D4[i+l,z,k]+=g*F(j-V,V*(p+1))
def build(G):
 st={}
 for (i,z,k),c in G.items():
  if c: st.setdefault((z,k),{})[i]=c
 out={}
 for (z,k),A in st.items():
  out[z,k]=[cert((2*n+1)*mu[n]*sum(c*mu[n+i] for i,c in A.items())) for n in range(M+1)]
 # tail factor uses monotonic ratio of combined upper envelope; (2n+1) retained
 msum=sum(abs(c) for c in G.values())
 power=QMAX**(M+1)*(2*M+3)/(1-F(7,8))
 return out,cert(msum*power)[1]
G0,E0=build(F0);Gd,Ed=build(D0);G4,E4=build(D4);G4f,E4f=build(F4)
assert QMAX*F(2*M+5,2*M+3)<F(7,8)
# e^4<55 and exp Taylor tail ≤55*4^29/29!, angular denominator≤8
E4+=cert(F(55*4**29*16,factorial(29))*sum((j+2)*F(abs(n),d)*V**j for j,u in enumerate(U) for (_,n,d) in u))[1]
E4f+=cert(F(55*4**29*16,factorial(29))*sum(F(abs(n),d)*V**j for j,u in enumerate(U) for (_,n,d) in u))[1]
def ev(P,Z,K,Q,der=None):
 st={}
 for (z,k),A in P.items():
  if der==0:
   if not z:continue
   c=h(A,Q);c=(z*c[0],z*c[1]);z-=1
  elif der==1:
   if not k:continue
   c=h(A,Q);c=(k*c[0],k*c[1]);k-=1
  elif der==2:c=h(diff(A),Q)
  else:c=h(A,Q)
  st[z,k]=c
 return h([h([st.get((z,k),(0,0)) for k in range(6)],K) for z in range(6)],Z)
def enclosure(P,E,Z,K,Q):
 zz=sum(Z)//2;kk=sum(K)//2;qq=sum(Q)//2
 a=ev(P,exact(zz),exact(kk),exact(qq))
 for n,X in enumerate((Z,K,Q)):
  mid=sum(X)//2
  a=add(a,mul(ev(P,Z,K,Q,n),(X[0]-mid,X[1]-mid)))
 return inc(a,E)
todo=[(S//2,21*S//32,0)]
N=dep=0; margins=[S,S,S,S]
while todo:
 a,b,l=todo.pop(); Z=(a,b);K=(bracket(a)[0],bracket(b)[1]);Q=mul(add(exact(S),Z),K)
 assert Q[1]*64<=53*S
 A=enclosure(G0,E0,Z,K,Q); B=enclosure(Gd,Ed,Z,K,Q); C=enclosure(G4,E4,Z,K,Q); D=enclosure(G4f,E4f,Z,K,Q)
 if K[0]*100>=49*S and B[0]>0 and A[1]+4*B[1]<0 and D[1]<0 and D[1]+4*C[1]<0:
  N+=1; dep=max(dep,l); margins=[min(x,y) for x,y in zip(margins,[B[0],-(A[1]+4*B[1]),-D[1],-(D[1]+4*C[1])])]
 else:
  assert l<18,(a/S,b/S,[i/S for i in [B[0],A[1]+4*B[1],D[1],D[1]+4*C[1]]])
  mid=(a+b)//2;todo.extend([(a,mid,l+1),(mid,b,l+1)])
print('PASS',N,dep,margins,[u/S for u in margins],[E0/S,Ed/S,E4/S,E4f/S])
