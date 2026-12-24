
from itertools import product,combinations
from collections import Counter,defaultdict
from hashlib import sha256
from k5_q15_geometry import orbit,converges,INC,POS
E=tuple(combinations(range(5),2))
def d(a,n):return tuple(sum(a[i] for i in S)-n for S in INC)
def rel(a,n,v,j):
    f=POS[tuple(sorted((v,j)))]
    K=tuple((POS[tuple(sorted((v,k)))],POS[tuple(sorted((j,k)))]) for k in range(5) if k not in (v,j))
    D=-3*n+4*a[f]+2*sum(a[r] for r,t in K);assert D%2
    R=Counter()
    for r,t in K:
        for w,sgn in ((f,-1),(t,1)):
            b=list(a);b[r]-=1;b[w]+=1;b=tuple(b)
            if not converges(b,n):return None
            R[orbit(b)]+=sgn*(n-2*a[w]-2)
    return D,tuple(sorted((b,c) for b,c in R.items() if c))

from fractions import Fraction as F
def cuts():
 L=[]
 for mask in range(1,(1<<10)-1):
  A=[i for i in range(10) if mask>>i&1];uf=list(range(5));rk=0
  def grab(k):
   while uf[k]!=k:k=uf[k]
   return k
  for i in A:
   v,j=E[i];v,j=grab(v),grab(j)
   if v!=j:rk+=1;uf[v]=j
  L.append((A,len(A)-rk))
 assert len(L)==1022
 return L
P=cuts()
def full(a,n,v,j):
 f=POS[tuple(sorted((v,j)))]
 R=rel(a,n,v,j)
 assert R is not None
 U=Counter(dict(R[1]));U[a]+=R[0]
 V=[a]
 for k in range(5):
  if k in (v,j):continue
  r=POS[tuple(sorted((v,k)))];t=POS[tuple(sorted((j,k)))]
  for u in (f,t):
   y=list(a);y[r]-=1;y[u]+=1;V.append(tuple(y))
 assert len(V)==7
 margin=min(2*sum(y[i] for i in S)-n*h for y in V for S,h in P)
 assert margin>0
 return U,margin

from math import gcd
from itertools import combinations
from k5_q15_geometry import orbit,converges
def line(m,p):
    return (2,2,m-1,m-1,m-1,p,m+1-p,m-p,p+1,m)
def tog(a):
    b=list(a);b[2]+=1;b[3]-=1;return tuple(b)
moves=tuple((r,u) for r,x in enumerate(E) for u,y in enumerate(E) if r!=u and set(x)&set(y))

from k5_q15_gamma_cached_direct import terms
from hashlib import sha256
n=15;m=7
L=[]
for p in range(1,4):
 a=line(m,p);b=tog(a);A,B=map(orbit,(a,b));pp=p if p>=2 else m-p
 q=list(line(m,pp));q[0]-=1;q[2]+=1;q=tuple(q)
 R,margin=full(q,n,0,1);g=2*m-3
 assert {x:c for x,c in R.items() if c and min(d(x,n))>0}=={A:-g,B:-g}
 U=[(a,F(c,g)) for a,c in sorted(R.items()) if c and a not in (A,B)]
 V=[F(0),F(0)]
 for a,c in U:
    t=terms(a)
    for i,z in enumerate(t):V[i]+=c*z
    L.append(f"{p}\t{''.join(map(str,a))}\t{c}\n")
 print("Q15 INDEPENDENT DIRECT SUM",p,"".join(map(str,A)),"".join(map(str,B)),V,"cut-margin",margin,flush=True)
print("Q15 DIRECT SUM RHS SHA",sha256(''.join(L).encode()).hexdigest())
