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
from functools import lru_cache
@lru_cache(maxsize=300000)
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
RAW=set();UsedDeep={};TRACK_RAW=True
def plus(Q,S,z):
 for a,b in S.items():
  v=Q.get(a,F(0))+z*b
  if v:Q[a]=v
  elif a in Q:del Q[a]
@lru_cache(maxsize=30000)
def frow(a,v,j):
 f,P,L=ctx[v,j]
 c=-3*n+4*a[f]+2*sum(a[r] for r,t in P)
 M=Counter({a:c})
 if TRACK_RAW:RAW.add(a)
 for r,t in P:
  for u,s in ((f,-1),(t,1)):
   b=move(a,r,u);assert converges(b,n)
   if TRACK_RAW:RAW.add(b)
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
T3=["1159852989","1159852998","1159861899","1159861998","1159895991","1159896981","1159897971","1159942989","1159942998","1159949919","1159951899","1159951989","1159959918","1159969917","1159979916","1159989915","1159991985","1159991994","1159992975","1159992984","1159992993","1159993965","1159993974","1159993983","1159993992","1159994955","1159994964","1159994973","1159994982","1159994991","1159995954","1159995963","1159995972","1159995981","1159996962","1159996971","1168843989","1168843998","1168852899","1168852998","1168933989","1168933998","1168942899","1168942989","1168942998","1177834989","1177834998","1177924989","1177924998","1177933899","1177933998","1199924769","1199924859","1199924994","1199933679","1199933994","1249762989","1249762998","1249799619","1249799961","1249852989","1249852998","1249899519","1249899951","1249959918","1249969917","1249979916","1249989915","1249992966","1249992975","1249992984","1249993956","1249993965","1249993974","1249993983","1249994946","1249994955","1249994964","1249994973","1249994982","1249995936","1249995945","1249995954","1249995963","1249995972","1249995981","1249996926","1249996935","1249996944","1249996953","1249996962","1249996971","1249997916","1249997925","1249997934","1249997943","1249997952","1249997961","1249998915","1249998924","1249998933","1249998942","1249998951","1249999419","1249999914","1249999923","1249999932","1249999941","1258753989","1258753998","1258762899","1258762998","1258799529","1258843989","1258843998","1258852899","1258852989","1258899429","1258899519","1258999329","1267744989","1267744998","1267753899","1267753998","1267799439","1267834989","1267834998","1267843899","1267843989","1267843998","1267899339","1267899429","1267933899","1267933989","1267999239","1267999329","1299933579","1299933669","1299958329","1299967239","1299967329","1339699971","1339799961","1339899951","1339993947","1339993956","1339994937","1339994946","1339994955","1339995927","1339995936","1339995945","1339996917","1339996926","1339996935","1339996944","1339997916","1339997925","1339997934","1339998915","1339998924","1339998933","1339999914","1339999923","1348663989","1348663998","1348753989","1348753998","1357654989","1357654998","1357663899","1357663998","1357744989","1357744998","1357753899","1357753989","1366645989","1366645998","1366744899","1366744998","1399958229","1399967229","1447564989","1447564998","1456555989","1456555998","1456564899","1456564998","1456654899","1456654989","1555555899","2239992957","2239992966","2239992975","2239992984","2239993947","2239993956","2239993965","2239993974","2239993983","2239994946","2239994955","2239994964","2239994973","2239994982","2239995954","2239995963","2239995972","2239996962","2248662999","2248752999","2248842999","2257653999","2257743999","2257752999","2257833999","2266644999","2266734999","2266833999","2347563999","2347653999","2347743999","2356554999","2356644999","2356653999","2446464999","2446554999","2455455999","2455545999"]
assert sha256(('\n'.join(T3)+'\n').encode()).hexdigest()=="eb96d8b3fc03773394620a26e5acdafe9f169eaa4c551e26d22fdace9cbdbd0e"
P3={tuple(map(int,t)):i for i,t in enumerate(T3)}
FIRST={**X,**{a:12+j for a,j in L.items()},**{a:42+j for a,j in P5.items()},**{a:101+j for a,j in P4.items()},**{a:191+j for a,j in P3.items()}}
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
 if k>=4:
  dd=profile(a)
  for j in range(5):
   if dd[j]!=-k:continue
   for v in range(5):
    if v!=j and valid(a,v,j):
     R=dict(frow(a,v,j));c=R.pop(a)
     if all(degree(b)<k for b in R):
      SINGLE[a]=(a,v,j,c);return c,R
 for b,v,j,c,R in shallow_rows(a):
  if all(degree(t)<k for t in R):
   SINGLE[a]=(b,v,j,c);return c,R
 return None

PAIR={}
@lru_cache(None)
def twocol(a):
 k=degree(a);Q=[a];E={a:(F(1),{})}
 for t in Q:
  if len(Q)>1200:raise MemoryError("bounded affine plateau graph")
  u,V=E[t]
  S=one(t)
  if S is not None:
   c,R=S;W=dict(R)
   plus(W,V,c);PAIR[a]=(len(Q),"anchor",t)
   return c*u,W
  for b,v,j,c,R in shallow_rows(t):
   other=[(x,y) for x,y in R.items() if degree(x)==k]
   if len(other)!=1:continue
   x,d=other[0];r=F(-c,d);u1=r*u;V1={y:r*z for y,z in V.items()}
   plus(V1,{y:z for y,z in R.items() if y!=x},F(-1,d))
   if x in E:
    u0,V0=E[x]
    if u1!=u0:
     plus(V1,V0,F(-1));PAIR[a]=(len(Q),"nonunit",x)
     return u1-u0,V1
   else:E[x]=(u1,V1);Q.append(x)
 return None
@lru_cache(None)
def shallow(a):
 Y=one(a)
 if Y is not None:return Y
 Y=twocol(a)
 if Y is not None:return Y
 k=degree(a)
 for b,v,j,c,R0 in shallow_rows(a):
  pairs=[]
  for q,d in R0.items():
   if degree(q)<k:continue
   S=one(q)
   if S is None:S=twocol(q)
   if S is None:break
   pairs.append((q,d,S[0],S[1]))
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
 if k<3:return {}
 if a in FIRST:return {FIRST[a]:F(1)}
 if k==3:return {}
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


def domain(k):
 if k==0:
  from k5_q15_geometry import enumeration
  return {a for a in enumeration(n) if min(profile(a))==0}
 s=n-k;U=set()
 for star in combinations_with_replacement(range(1,m+1),4):
  if sum(star)!=s:continue
  caps=tuple(min(m-1,star[i]+star[j]-1) for i,j in combinations(range(4),2))
  suffix=tuple(sum(caps[i:]) for i in range(7))
  def bounded(k,z,T):
   if k==6:
    if z==0:yield T
    return
   for x in range(max(0,z-suffix[k+1]),min(z,caps[k])+1):
    yield from bounded(k+1,z-x,T+(x,))
  for e in bounded(0,s-3,()):
   a=star+tuple(m-x for x in e)
   if converges(a,n) and min(profile(a))==-k:U.add(orbit(a))
 return U


from collections import deque
from resource import getrusage,RUSAGE_SELF
from time import monotonic
def vec(A,B,c=1):return (A[0]+c*B[0],A[1]+c*B[1])
ZERO=(F(0),F(0))
def read(path,depth,count):
 d={}
 for line in Path(path).read_text().splitlines():
  a,A,B=line.split("\t");a=tuple(map(int,a));assert a not in d and converges(a,n)
  assert (depth is None and degree(a)<0) or degree(a)==depth
  d[a]=F(A),F(B)
 assert len(d)==count
 return d
def main():
 global TRACK_RAW
 from sys import argv
 args=argv[1:];controls=None
 if "--controls" in args:
  i=args.index("--controls");controls=args[i+1];args=args[:i]+args[i+2:]
 p,z,a,b,*Opts=args;t1=monotonic()

 def filesha(path):
  h=sha256()
  with open(path,"rb") as f:
   while chunk:=f.read(2**20):h.update(chunk)
  return h.hexdigest()
 pins={None:(p,149925,"131afeabdc234c53e1efb1285e4636da55c135b4287dfe87a27bf3ffdf38994a"),
       0:(z,116679,"357d031efeaa87aa30665eef04f9925626adc1cf7d71b60227bac47af23016b6"),
       1:(a,103613,"ab03b9875c72543e5cf3ba7ef1a6682b9c74663530e4ea14ab52f9440139a616"),
       2:(b,77417,"8d152ae454ade8c306ad9e5b5a9dc583265ac25bd04ae801105737227e294a35")}
 for file,count,pin in pins.values():assert filesha(file)==pin
 table={};loaded=set();exception_leaf=set();TRACK_LEAF=True
 def load(k):
  if k in loaded:return
  f,count,pin=pins[k];V=read(f,k,count)
  assert table.keys().isdisjoint(V)
  table.update(V);loaded.add(k)
  print("DEEP_LOAD_LOWER",k,count,len(table),flush=True)
 def lower(a):
  k=degree(a);assert k<3
  load(k if k>=0 else None)
  if TRACK_LEAF:exception_leaf.add(a)
  return table[a]
 load(2)
 print("DEEP_AUTHENTICATED_INPUT",sum(t[1] for t in pins.values()),"initially_loaded",len(table),getrusage(RUSAGE_SELF).ru_maxrss,flush=True)
 EX={};SOLVED=[];originals=set()
 @lru_cache(maxsize=65000)
 def affine(a):
  k=degree(a)
  if k<3:return {},lower(a)
  if a in FIRST:return {FIRST[a]:F(1)},ZERO
  c,R=reduction(a)
  Q={};Y=ZERO
  for b,h in R.items():
   B,Y0=affine(b)
   h=F(-h,c);plus(Q,B,h);Y=vec(Y,Y0,h)
  return Q,Y
 def reduction(a):
  k=degree(a)
  if k<8:
   c,R=shallow(a)
  else:
   v,w,c,_=reducing(a,k);R=dict(frow(a,v,w));assert R.pop(a)==c
  assert all(degree(b)<k for b in R)
  return c,R

 locks={7:"a7e877f166f0d0e44a2bb80f1ef0d794a3ed592482d751bc96dcd64c41aba729",6:"0e3827f25c837ee796f1ceac7bfb045ee4751df32a4a0966d97f936a82fccdf0",5:"924c22eb48e15260b7853b83e8552cd669988d68dc9e4d1749948ceae01d040b",4:"1f60bdea6207ef3a3933e2dbfe7a2170b7bad9ae49d24d66d8f11375b3038cfb",3:"da75eb468238a5d39b60aa3cf3d748989b001696835461de5e07cbe275cc72ab"}
 for floor,A,lo,hi in ((7,X,0,12),(6,L,12,42),(5,P5,42,101),(4,P4,101,191),(3,P3,191,420)):
  choose=lambda a:lo<=a<hi
  roots,rows=matrix(A,choose,SOLVED)
  keys=sorted(rows)
  lock=sha256(''.join(repr((x,rows[x]))+'\n' for x in keys).encode()).hexdigest()
  assert lock==locks[floor],(floor,lock)
  print("DEEP SYMBOLIC PIN",floor,len(roots),len(keys),lock,flush=True)
  rhs={}
  for S in keys:
   a,v,w,pivot=rows[S];Q={};Y=ZERO
   for b,c in frow(a,v,w).items():
    B,Z=affine(b);plus(Q,B,c);Y=vec(Y,Z,c)
   for H in SOLVED:
    for t in tuple(Q):
     if t in H:
      c=Q.pop(t);plus(Q,H[t],c);Y=vec(Y,EX[t],c)
   assert tuple((j,c/pivot) for j,c in sorted(Q.items()))==S,(floor,a,v,w)
   rhs[S]=vec(ZERO,Y,-1/pivot)
  F0,W=echelon(rows,choose)
  H={i:{j:-c for j,c in R.items() if j!=i} for i,R in F0.items()}
  assert len(H)==hi-lo and all(t>=hi for R in H.values() for t in R)
  for i,V in W.items():
   y=ZERO
   for j,c in V.items():y=vec(y,rhs[keys[j]],c)
   EX[i]=y
  SOLVED.append(H)
  originals.update((a,v,w) for a,v,w,q in rows.values())
  print("DEEP EXACT AFFINE",floor,len(roots),len(keys),len(H),"leaf",len(exception_leaf),getrusage(RUSAGE_SELF).ru_maxrss,monotonic()-t1,flush=True)
 assert len(exception_leaf)==20103 and loaded=={2},(len(exception_leaf),loaded)
 TRACK_LEAF=False
 for H in reversed(SOLVED):
  for i,B in H.items():
   Y=EX[i]
   for j,c in B.items():Y=vec(Y,EX[j],c)
   EX[i]=Y
 assert len(EX)==420
 for a,i in FIRST.items():table[a]=EX[i]
 def eval_one(a):
  if a in table:return table[a]
  k=degree(a)
  if k<3:return lower(a)
  # Try cheaply proving depth reduction at current source before searching
  # neighbouring rows. This only affects performance, not exactness.
  direct=None
  if k<8:
   for j,d in enumerate(profile(a)):
    if d!=-k:continue
    for v in range(5):
     if v==j or not valid(a,v,j):continue
     f,U,_=ctx[v,j]
     if any(degree(move(a,r,t))>=k for r,w in U for t in (f,w)):continue
     R=dict(frow(a,v,j));c=R.pop(a);direct=(c,R);break
    if direct is not None:break
  c,R=direct if direct is not None else reduction(a)
  val=ZERO
  for b,z in R.items():
   val=vec(val,eval_one(b),F(-z,c))
  return val
 for a,v,w in sorted(originals):
  Y=ZERO
  for b,c in frow(a,v,w).items():Y=vec(Y,eval_one(b),c)
  assert Y==ZERO,(a,v,w,Y)
 print("DEEP ORIGINAL_RHS",len(originals),flush=True)
 TRACK_RAW=False
 affine.cache_clear();one.cache_clear();twocol.cache_clear();shallow.cache_clear();frow.cache_clear();shallow_rows.cache_clear();RAW.clear()
 def arctan(r):
  z=sum((F((-1)**i,(2*i+1)*r**(2*i+1)) for i in range(25)),F(0));return z,z+F(1,51*r**51)
 p,q=arctan(5);r,s=arctan(239);P=(16*p-4*s,16*q-4*r)
 for k in range(3,16):
  U=domain(k);N=0;H=sha256();ct=monotonic()
  of=(open(Path(Opts[1])/f"depth{k}.tsv","wb") if Opts else None)
  for a in sorted(U):
   C,D=eval_one(a);table[a]=(C,D);N+=1
   assert min(C+p*p*D for p in P)>0
   line=f"{''.join(map(str,a))}\t{C}\t{D}\n".encode()
   H.update(line)
   if of:of.write(line)
  if of:of.close()
  print("DEEP EXACT TABLE",k,N,H.hexdigest(),getrusage(RUSAGE_SELF).ru_maxrss,monotonic()-ct,flush=True)
  assert getrusage(RUSAGE_SELF).ru_maxrss<1000000
  one.cache_clear();twocol.cache_clear();shallow.cache_clear();frow.cache_clear();shallow_rows.cache_clear();RAW.clear()
 for label,A,B in [["1149861999","177051127/300527451635712","-3281129460495/1097581272385718321152"],["1149951999","-9254809/3913117859840","4216472001673515/8780650179085746569216"],["1139871999","1331167923/1252197715148800","198557654348889/8780650179085746569216"],["1139961999","-16158637/3913117859840","7326299528405055/8780650179085746569216"],["1129881999","191944369/107331232727040","274185922448295/627189298506124754944"],["1129971999","-519397307/39131178598400","23756330265433623/8780650179085746569216"],["1119891999","-29732131/319438192640","26205475427490645/1254378597012249509888"],["1128882999","0","44111983582953/1254378597012249509888"]]:
  assert table[tuple(map(int,label))]==(F(A),F(B))
 print("DEEP_ALTERNATE_SHAPE_EIGHT_CONTROLS",8,flush=True)
 if controls:
  raw=Path(controls).read_bytes()
  assert sha256(raw).hexdigest()=="5ad9b74f40b120c073e92d568c7d1458207c9aeec7cb701ed20804b6f26c7447"
  N0=0
  for line in raw.decode().splitlines():
   lab,A,B=line.split("\t");assert table[tuple(map(int,lab))]==(F(A),F(B));N0+=1
  assert N0==110
  print("DEEP_ALTERNATE_SHAPE_ALL_CONTROLS",N0,flush=True)
 Ndeep=len(table)-sum(pins[k][1] for k in loaded)
 assert Ndeep==124348 and Ndeep+sum(t[1] for t in pins.values())==571982
 print("FULL Q19 EXACT TABLE COMPLETE",571982,"deep",Ndeep,"lower_loaded",sorted(map(str,loaded)),getrusage(RUSAGE_SELF).ru_maxrss,monotonic()-t1,flush=True)
if __name__=="__main__":main()
