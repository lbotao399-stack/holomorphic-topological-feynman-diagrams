
from itertools import combinations_with_replacement,combinations
from collections import Counter
from hashlib import sha256
from k5_q15_geometry import E,INC,POS,orbit,converges
n=19;m=9
def comp(k,d):
 if d==1:
  yield (k,);return
 for i in range(k+1):
  for r in comp(k-i,d-1):yield (i,)+r
def profile(a):
 return tuple(sum(a[k] for k in I)-n for I in INC)
def move(a,r,u):
 b=list(a);b[r]-=1;b[u]+=1;return tuple(b)
def reducing(a,k):
 d=profile(a);assert d.count(-k)==1;j=d.index(-k)
 ref=tuple(a[i] for i in INC[j]);assert max(ref)<m
 W=tuple(v for v in range(5) if v!=j)
 weak=[T for T in combinations(W,3) if sum(a[POS[e]] for e in combinations(T,2))==m+1]
 assert len(weak)<=1
 for v in W:
  if weak and v in weak[0]:continue
  f=POS[tuple(sorted((v,j)))]
  r=[(POS[tuple(sorted((v,i)))],POS[tuple(sorted((j,i)))]) for i in W if i!=v]
  if any(a[i]<2 for i,l in r):continue
  c=-3*n+4*a[f]+2*sum(a[i] for i,l in r)
  assert c%2
  S=[move(a,i,g) for i,l in r for g in (f,l)]
  assert all(converges(b,n) and min(profile(b))==-k+1 for b in S)
  return v,j,c,tuple(S)
 raise AssertionError(('no reducing row',a,k))

from pathlib import Path
from fractions import Fraction as F
from functools import lru_cache
from hashlib import sha256
from k5_q15_geometry import INC,POS
n=19;m=9
TRI=tuple(combinations(range(5),3));TI={t:i for i,t in enumerate(TRI)}
TES=tuple(tuple(POS[e] for e in combinations(t,2)) for t in TRI)
ctx={}
for v in range(5):
 for j in range(5):
  if j==v:continue
  K=[i for i in range(5) if i not in (j,v)]
  J={(i,k):POS[tuple(sorted((i,k)))] for i in (v,j) for k in (v,j,*K) if i!=k}
  ctx[v,j]=(J[v,j],tuple((J[v,k],J[j,k]) for k in K),tuple(TI[tuple(sorted((v,*Z)))] for Z in combinations(K,2)))


T=("1119899991","1119991989","1119992979","1119992988","1119993969","1119993978","1119994959","1119994968","1119994977","1119995958","1119995967","1119996966")
X={tuple(map(int,t)):i for i,t in enumerate(T)}
assert sha256(('\n'.join(T)+'\n').encode()).hexdigest()=="36385c45a63109c7cbbc82966e1233fdb23a397aec82327a8265c72f191774ac"
R0=tuple((r,u) for r,e in enumerate(E) for u,f in enumerate(E) if r!=u and set(e)&set(f))
from collections import defaultdict
RAW=set();UsedDeep={}
def plus(Q,S,z):
 for a,b in S.items():
  v=Q.get(a,F(0))+z*b
  if v:Q[a]=v
  elif a in Q:del Q[a]
@lru_cache(maxsize=300000)
def frow(a,v,j):
 f,P,L=ctx[v,j]
 c=-3*n+4*a[f]+2*sum(a[r] for r,t in P)
 M=Counter({a:c});RAW.add(a)
 for r,t in P:
  for u,s in ((f,-1),(t,1)):
   b=move(a,r,u);assert converges(b,n);RAW.add(b)
   M[orbit(b)]+=s*(n-2*a[u]-2)
 return {b:c for b,c in M.items() if c}

T6=["1129898991","1129979919","1129989918","1129991988","1129991997","1129992978","1129992987","1129992996","1129993968","1129993977","1129993986","1129993995","1129994958","1129994967","1129994976","1129994985","1129994994","1129995957","1129995966","1129995975","1129995984","1129995993","1129996965","1129996974","1129996983","1129996992","1129997973","1129997982","1129997991","1129998981"]
assert sha256(('\n'.join(T6)+'\n').encode()).hexdigest()=="080a49dfe790b834664e0049a00d41950319ea6221b1be4af495f4274d88adb0"
L={tuple(map(int,t)):i for i,t in enumerate(T6)}
def near(A):
 Q=set(A)
 for a in A:
  for r,u in R0:
   if a[r]<2 or a[u]>=m:continue
   b=move(a,r,u)
   if converges(b,n):Q.add(orbit(b))
 return Q
def valid(a,v,w):
 d=profile(a);f,P,T0=ctx[v,w]
 return (d[w]<m and all(a[e]<m for e in INC[w]) and all(a[r]>=2 for r,t in P)
         and all(sum(a[e] for e in TES[k])>=m+2 for k in T0))
@lru_cache(maxsize=300000)
def degree(a):return -min(profile(a))

T5=["1139897991","1139898981","1139969919","1139979918","1139989917","1139991987","1139991996","1139992977","1139992986","1139992995","1139993967","1139993976","1139993985","1139993994","1139994957","1139994966","1139994975","1139994984","1139994993","1139995956","1139995965","1139995974","1139995983","1139995992","1139996964","1139996973","1139996982","1139996991","1139997972","1139997981","1199922789","1199922996","1229799981","1229899971","1229992968","1229992977","1229993958","1229993967","1229994948","1229994957","1229994966","1229995938","1229995947","1229995956","1229996928","1229996937","1229996946","1229996955","1229997918","1229997927","1229997936","1229997945","1229998917","1229998926","1229998935","1229998944","1229999916","1229999925","1229999934"]
assert sha256(('\n'.join(T5)+'\n').encode()).hexdigest()=="d1c4ce7f87898ee92ee5fbcb49d287f6579b87b5bbd7584fa71990ca2f576785"
P5={tuple(map(int,t)):i for i,t in enumerate(T5)}
T4=["1149896991","1149897981","1149959919","1149969918","1149979917","1149989916","1149991986","1149991995","1149992976","1149992985","1149992994","1149993966","1149993975","1149993984","1149993993","1149994956","1149994965","1149994974","1149994983","1149994992","1149995955","1149995964","1149995973","1149995982","1149995991","1149996963","1149996972","1149996981","1149997971","1199923779","1199923869","1199923995","1239799971","1239899961","1239969918","1239979917","1239989916","1239992967","1239992976","1239992985","1239993957","1239993966","1239993975","1239993984","1239994947","1239994956","1239994965","1239994974","1239994983","1239995937","1239995946","1239995955","1239995964","1239995973","1239995982","1239996927","1239996936","1239996945","1239996954","1239996963","1239996972","1239996981","1239997917","1239997926","1239997935","1239997944","1239997953","1239997962","1239997971","1239998916","1239998925","1239998934","1239998943","1239998952","1239998961","1239999915","1239999924","1239999933","1239999942","1239999951","1299968229","1299977229","2229992958","2229992967","2229993948","2229993957","2229993966","2229994947","2229994956","2229995955"]
assert sha256(('\n'.join(T4)+'\n').encode()).hexdigest()=="8d309b1ac4668d04b1378c1f608850bad32412b97c9e25ef12cb73277570165f"
P4={tuple(map(int,t)):i for i,t in enumerate(T4)}
FIRST={**X,**{a:12+j for a,j in L.items()},**{a:42+j for a,j in P5.items()},**{a:101+j for a,j in P4.items()}}
SINGLE={};BORROW={}
@lru_cache(maxsize=12000)
def shallow_rows(a):
 k=degree(a);Q=[]
 for b in sorted(near([a])):
  if degree(b)>k:continue
  for v,j in ctx:
   if not valid(b,v,j):continue
   M=frow(b,v,j);c=M.get(a,0)
   if c and all(degree(t)<=k for t in M):
    R=dict(M);R.pop(a);Q.append((b,v,j,c,R))
 return tuple(Q)
@lru_cache(None)
def one(a):
 k=degree(a)
 if k>=5:
  j=profile(a).index(-k)
  for v in range(5):
   if v!=j and valid(a,v,j):
    R=dict(frow(a,v,j));c=R.pop(a)
    if all(degree(b)<k for b in R):
     SINGLE[a]=(a,v,j,c);return c,R
 for b,v,j,c,R in shallow_rows(a):
  if all(degree(t)<k for t in R):
   SINGLE[a]=(b,v,j,c);return c,R
 return None
@lru_cache(None)
def shallow(a):
 Y=one(a)
 if Y is not None:return Y
 k=degree(a)
 for b,v,j,c,R0 in shallow_rows(a):
  pairs=[]
  for q,d in R0.items():
   if degree(q)<k:continue
   S=one(q)
   if S is None:break
   else:pairs.append((q,d,S[0],S[1]))
  else:
   R={t:F(c) for t,c in R0.items() if degree(t)<k}
   for q,d,h,S in pairs:plus(R,S,F(-d,h))
   BORROW[a]=(b,v,j,c,tuple(t for t,d,h,S in pairs))
   assert all(degree(t)<k for t in R)
   return c,R
 raise AssertionError(("missing shallow prior recipe",a,k))
@lru_cache(None)
def proj(a):
 k=degree(a)
 if k<4:return {}
 if a in FIRST:return {FIRST[a]:F(1)}
 if k==4:return {}
 if k<8:
  c,R=shallow(a)
 else:
  v,j,c,sh=reducing(a,k);R=dict(frow(a,v,j));assert R.pop(a)==c
  UsedDeep[a]=(v,j,c)
 P={}
 for b,d in R.items():plus(P,proj(b),F(-d,c))
 return P
def matrix(target, choose, solved):
 roots=near(target);rows={}
 for a in sorted(roots):
  for v,j in ctx:
   if not valid(a,v,j):continue
   M=frow(a,v,j);Q={}
   for b,c in M.items():plus(Q,proj(b),F(c))
   for H in solved:
    for t in tuple(Q):
     if t in H:
      c=Q.pop(t);plus(Q,H[t],c)
   if not Q:continue
   k=min(Q)
   if not choose(k):continue
   q=Q[k];rows.setdefault(tuple((a,c/q) for a,c in sorted(Q.items())),(a,v,j,q))
 return roots,rows
def echelon(rows,choose):
 F0={};W={}
 for k,(S,M) in enumerate(sorted(rows.items())):
  R=dict(S);T={k:F(1)}
  for j,Q in F0.items():
   if j in R:
    c=R[j];plus(R,Q,-c);plus(T,W[j],-c)
  J=[a for a in R if choose(a)]
  if not J:continue
  a=min(J);c=R[a]
  F0[a]={j:v/c for j,v in R.items()};W[a]={j:v/c for j,v in T.items()}
 for j in reversed(sorted(F0)):
  for i in sorted(F0):
   if i==j or j not in F0[i]:continue
   c=F0[i][j];plus(F0[i],F0[j],-c);plus(W[i],W[j],-c)
 return F0,W

solved=[];stages=[]
for floor,A,lo,hi in ((7,X,0,12),(6,L,12,42),(5,P5,42,101),(4,P4,101,191)):
 choose=lambda a:lo<=a<hi
 roots,Rows=matrix(A,choose,solved)
 F0,W=echelon(Rows,choose)
 H={i:{j:-c for j,c in R.items() if j!=i} for i,R in F0.items()}
 sha=sha256(''.join(repr((r,w))+'\n' for r,w in sorted(Rows.items())).encode()).hexdigest()
 print("LAYER",floor,len(roots),len(Rows),"rank",len(H),"needed",hi-lo,"SHA",sha,"single",len(SINGLE),"borrow",len(BORROW),"deep",len(UsedDeep),flush=True)
 if len(H)<hi-lo:break
 assert all(t>=hi for P in H.values() for t in P)
 solved.append(H)
import numpy as np
M=np.zeros((10,1022),dtype=np.int16);C=np.zeros(1022,dtype=np.int16)
for z in range(1,1023):
 U=list(range(5));rank=size=0
 def f(x):
  while U[x]!=x:x=U[x]
  return x
 for r,(i,j) in enumerate(E):
  if z>>r&1:
   size+=1;M[r,z-1]=2;i,j=f(i),f(j)
   if i!=j:U[i]=j;rank+=1
 C[z-1]=size-rank
RR=sorted(RAW)
margin=min(int((np.array(RR[k:k+256],dtype=np.int16)@M-n*C).min()) for k in range(0,len(RR),256))
assert margin>0
print("LAYER INDEPENDENT CUTS",len(RR),margin,flush=True)
