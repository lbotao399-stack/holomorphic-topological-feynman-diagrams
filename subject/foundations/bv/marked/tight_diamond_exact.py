from itertools import combinations,product
from collections import Counter
from fractions import Fraction as R
import sympy as sy
import sys,hashlib,json
import odd_three_point as solver,gutil,halfq
E=((0,1),(0,2),(0,3),(1,2),(1,3),(2,3))
m,h=0,5
n=3;V=(0,1,2)
X=[[int(i==a)-int(i==b) for i in V] for a,b in E]
B=11;pw=[B**i for i in range(len(E))]
def glue(S):
    A=[{i} for i in range(4)]
    for j in S:
      a,b=E[j]
      if A[a]==A[b]:return None
      for v in A[a]|A[b]:A[v]=A[a]|A[b]
    return tuple(sorted({tuple(sorted(q)) for q in A}))
F=[]
for S in combinations(range(6),2):
 T=glue(S)
 if T is not None:
    Q=next(set(a) for a in T if 3 not in a)
    F.append((tuple(sum(X[j][v] for v in Q) for j in range(6)),sum(pw[j] for j in range(6) if j not in S)))
U=[sum(pw[j] for j in range(6) if j not in S) for S in combinations(range(6),3) if glue(S) is not None]
def P(i,j):
 return {z:a[i]*a[j] for a,z in F if a[i]*a[j]}
def mul(A,B):
 C=Counter()
 for i,a in A.items():
  for j,b in B.items():C[i+j]+=a*b
 return {i:v for i,v in C.items() if v}
S=[j for j in range(6) if j not in (m,h)]
N=Counter()
for Du in combinations(S,2):
 rows=[]
 r0=tuple(a for x in X[m] for a in (x,0))
 r1=tuple(a for x in X[m] for a in (0,x))
 rows=[r0,r1]
 for e in S:rows.append(tuple(a for x in X[e] for a in ((0,x) if e in Du else (x,0))))
 d=int(sy.Matrix(rows).det())
 if not d:continue
 A,b=Du
 c,e=[j for j in S if j not in Du]
 for x,y in ((2,4),(4,2)):
  Q0=mul(P(A,x),P(b,y))
  for cp in (mul(P(c,e),P(h,h)),mul(P(c,h),P(e,h)),mul(P(c,h),P(e,h))):
   for j,v in mul(Q0,cp).items():N[j]+=d*v
N={j:v for j,v in N.items() if v}
def div(N):
 R=N.copy();Q={};p=max(U)
 while R:
  k=max(R);v=R[k]
  if any(k//b%B<p//b%B for b in pw):return None
  g=k-p;Q[g]=v
  for z in U:
    j=g+z;t=R.get(j,0)-v
    if t:R[j]=t
    else:R.pop(j,None)
 return Q
num=R(11,2)
print('RAW',len(F),len(U),len(N),flush=True)
while (P0:=div(N)) is not None:
 N=P0;num-=1;print('DIV',len(N),num,flush=True)
out=[R(0),R(0)];O=[]
for key,w in sorted(N.items()):
 a=[R(key//b%B) for b in pw];a[h]+=R(1,2)
 assert gutil.convergent(E,a,num)
 # solver K4 order puts edge 23 ahead of 13.
 f=solver.tetrahedron(a[:3],(a[3],a[5],a[4]),num)
 g=halfq.wheel_value(a[:3],(a[3],a[5],a[4]),num)
 z={(('sqrtpi',k),):v for k,v in zip((2,6),f) if v}
 assert g==z,(a,f,g)
 for j in range(2):out[j]+=w*f[j]
 O.append(([str(x) for x in a],w))
print('DIGEST',hashlib.sha256(json.dumps(O,separators=(',',':')).encode()).hexdigest())
print('RAW_PROJECTIVE_PI_PI3',out)
print('NORMALIZED_MOMENT',tuple(x/2 for x in out))
