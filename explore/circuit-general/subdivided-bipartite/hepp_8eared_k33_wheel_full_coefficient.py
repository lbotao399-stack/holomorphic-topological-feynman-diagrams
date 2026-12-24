"""Exact collected cofactor/Bessel closure for the W4 secondary core."""
from itertools import combinations
from functools import lru_cache
from collections import Counter
from math import prod
from fractions import Fraction as F
import sympy as S
import sys

E=[(4,i) for i in range(4)]+[(i,(i+1)%4) for i in range(4)]
C=S.zeros(4,8);B=S.Matrix([[int(v==a)-int(v==b) for a,b in E] for v in range(4)])
for i in range(4):
 C[i,i]=1; C[i,(i+1)%4]=-1; C[i,4+i]=1
assert C*B.T==S.zeros(4,4)
GS=tuple(range(8)); io=tuple(range(1,8)); t=[1<<(4*i) for i in GS]
MASK=0x88888888
def small_det(M):
 a=[list(map(int,r)) for r in M.tolist()];sg=1;den=1;n=len(a)
 for i in range(n-1):
  k=next((k for k in range(i,n) if a[k][i]),None)
  if k is None:return 0
  if k!=i:a[i],a[k]=a[k],a[i];sg=-sg
  d=a[i][i]
  for j in range(i+1,n):
   for l in range(i+1,n):a[j][l]=(d*a[j][l]-a[j][i]*a[i][l])//den
   a[j][i]=0
  den=d
 return sg*a[-1][-1]
@lru_cache(None)
def det(A):return small_det(C[:,list(A)])
trees=[A for A in combinations(GS,4) if det(A)]
assert len(trees)==45
Wdiag={i:{sum(t[j] for j in A):1 for A in trees if i not in A} for i in GS}
W={}
for e,f in combinations(GS,2):
 W[e,f]={sum(t[j] for j in A):-det((*A,e))*det((*A,f)) for A in combinations(GS,3)
   if e not in A and f not in A and det((*A,e))*det((*A,f))}
def bad(k):
 return k & MASK & ((k<<1)|(k<<2))
def mult(a,b,q=0):
 r={}
 for i,x in a.items():
  for j,y in b.items():
   k=i+j+q
   if not (k & MASK & ((k<<1)|(k<<2))):r[k]=r.get(k,0)+x*y
 return {k:v for k,v in r.items() if v}
def add(a,b,s=1):
 for k,v in b.items():a[k]=a.get(k,0)+s*v
@lru_cache(None)
def wick(A):
 if not A:return {0:1}
 r={};e=A[0]
 for j,f in enumerate(A[1:],1):
  T=(*A[1:j],*A[j+1:])
  if e==f:
   add(r,mult(wick(T),Wdiag[e]))
  elif W[e,f]:
   q=(t[e] if e in T else 0)+(t[f] if f in T else 0)
   add(r,mult(wick(T),W[e,f],q))
 return {k:v for k,v in r.items() if v}
Aset=[]
for A in combinations(io,3):
 R=tuple(i for i in io if i not in A)
 h=det((0,*A))*det(R)*(-1)**sum(a>b for a in A for b in R)
 if h:Aset.append((A,R,h))
assert len(Aset)==14
sources=((1,2,-1,-2),(2,1,0,-1))
Ys=[[{} for _ in GS] for L in sources]
for T in trees:
 tc=tuple(i for i in GS if i not in T);mask=sum(t[j] for j in T)
 Z=B[:,list(tc)].inv()
 for L,Y in zip(sources,Ys):
  for e,v in zip(tc,Z*S.Matrix(L)):
   if v:
    assert v.q==1
    Y[e][mask]=int(v)
print("wheel stars / forest sectors",len(trees),len(Aset),[list(map(len,Y)) for Y in Ys],flush=True)

# The wheel dual spoke i is original rim i, and dual rim i is original spoke i+1.
def exponent(k):
 a=[10-((k>>(4*i))&15) for i in GS]
 return tuple(a[4:])+tuple([*a[1:4],a[0]])
def matroid_valid(a):
 for S in circuits:
  if 2*sum(a[i] for i in S)<=21*loops[S]:return False
 return True
circuits=[];loops={}
for mask in range(1,31):
 Q=tuple(i for i,(a,b) in enumerate(E) if (mask>>a&1) and (mask>>b&1))
 ell=len(Q)-mask.bit_count()+1
 if ell>0:circuits.append(Q);loops[Q]=ell
@lru_cache(None)
def key(k):
 a=exponent(k)
 if not matroid_valid(a):return None
 # D4 rotations on rim and spokes, as well as reflected labelings.
 vv=[]
 for st in range(4):
  for bend in (1,-1):
   p=[(st+i*bend)%4 for i in range(4)]
   rims=[(p[i] if bend==1 else p[(i+1)%4])+4 for i in range(4)]
   b=[a[i] for i in p+rims]
   d=(b[1],b[3],0)
   w=tuple(sorted(((b[0],b[4],b[7]),(b[2],b[5],b[6]))))
   vv.append((d,w))
 return min(vv)
G=[Counter(),Counter()]
for A,R,h in Aset:
 print("computing real set",A,flush=True)
 WA=wick(tuple(sorted((*io,*A))))
 print('  Wick collected',len(WA),flush=True)
 g=sum(t[e] for e in R); WA={k+g:v for k,v in WA.items() if not bad(k+g)}
 for i,Y in enumerate(Ys):
  Z=WA
  for e in sorted(R,key=lambda j:len(Y[j])):
   Z=mult(Z,Y[e])
  for k,c in Z.items():
   G[i][k]+=h*c
  print("  source",i,"expanded",len(Z),"grouped",len(G[i]),"cache",wick.cache_info(),flush=True)
  del Z
 G=[Counter({k:v for k,v in P.items() if v}) for P in G]
 print("  nonzero orbits after collection",list(map(len,G)),flush=True)
print("raw collected",list(map(len,G)),flush=True)
GG=[]
for Z in G:
 X=Counter()
 for k,c in Z.items():
  if not c:continue
  z=key(k)
  assert z is not None,(exponent(k),c)
  X[z]+=c
 GG.append(Counter({k:v for k,v in X.items() if v}))
G=GG
print('complete convergent wheel orbit counts',list(map(len,G)),flush=True)
if '--shape-only' in sys.argv:raise SystemExit
import odd_three_point as otp
from math import lcm
q=F(21,2)
star_set=set()
group={}
Ldirect=1
for i,terms in enumerate(G):
 for (d,stars),w in terms.items():
  star_set.update(stars)
  c=w*prod(otp.gamma(q-v)[0] for v in d if v)
  diffusion=int(-2*(q-d[1]))
  dest=group.setdefault(stars,{}).setdefault(diffusion,[F(0),F(0)])
  dest[i]+=c;Ldirect=lcm(Ldirect,c.denominator)
print('star pairs/types, direct denominator digits',len(group),len(star_set),len(str(Ldirect)),flush=True)
Sraw={a:otp._unit_star(tuple(q-x for x in a),q) for a in sorted(star_set)}
LS=1
for P in Sraw.values():
 for c in P.values():LS=lcm(LS,c.denominator)
print('star common denominator digits',len(str(LS)),flush=True)
def pack(X):
 a,b,c=X
 assert -32<=a<20 and -32<=b<20 and -32<=c<20
 return (a+32)+128*(b+32)+16384*(c+32)
def unpack(k):
 return ((k&127)-64,((k>>7)&127)-64,(k>>14)-64)
ST={a:tuple((pack(k),int(v*LS)) for k,v in P.items()) for a,P in Sraw.items()}
out=[Counter(),Counter()]
for j,((a,b),weights) in enumerate(group.items()):
 if j%5000==0:print('group',j,'of',len(group),'terminal support',len(out[0]),len(out[1]),flush=True)
 R={}
 for k,v in ST[a]:
  for l,w in ST[b]:R[k+l]=R.get(k+l,0)+v*w
 for shift,(w0,w1) in weights.items():
  q0=int(w0*Ldirect);q1=int(w1*Ldirect)
  if q0:
   for k,v in R.items():out[0][k+shift]+=q0*v
  if q1:
   for k,v in R.items():out[1][k+shift]+=q1*v
assert all(all(-50<r<50 for r in unpack(k)) for T in out for k in T)
for i,pol in enumerate(out):
 ans=[F(0),F(0)]
 for k,w in pol.items():
  if w:
   for j,v in enumerate(otp._with_measure(*unpack(k),q)):ans[j]+=w*v
 f=F(1,LS*LS*Ldirect*32*(-96 if i==0 else 16))
 result=[v*f for v in ans]
 assert result==([F(13850671,81081000),F(-14370613,830269440)] if i==0 else [F(-4675351,81081000),F(231013,39536640)])
 print("exact W4 coefficients of pi^2/pi^4 for invariant",i,result,flush=True)
