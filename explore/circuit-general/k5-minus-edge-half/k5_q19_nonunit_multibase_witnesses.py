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
def witness(target,rows,cutoff=3):
 n=19;target=tuple(map(int,target));q=Counter();ms=[]
 for c,label,v,j in rows:
  a=tuple(map(int,label));u,m=full(a,n,v,j);ms.append(m)
  for b,z in u.items():q[b]+=c*z
 assert {b:z for b,z in q.items() if z and min(d(b,n))>=cutoff}=={target:1}
 rhs=tuple(("".join(map(str,a)),-z) for a,z in sorted(q.items()) if z and a!=target)
 print("EXACT SINGLETON MOD MIN<"+str(cutoff),target,"coefficients",rows,"RHS",rhs,"cut margins",ms)
witness("1678778454",((F(1,3),"1678768455",2,4),(-F(1,5),"1668778455",2,0)))
witness("5566656657",((F(1),"5557557666",0,4),(F(1,9),"4566657576",1,0),(-F(1,7),"5556566667",1,0)))
S,B,T=(tuple(map(int,s)) for s in ("2288766666","2289765666","2388766566"))
for t in (0,1,2,3,20):
 n=19+10*t
 a,b,c=(tuple(x+3*t for x in s) for s in (S,B,T));u,m=full(a,n,1,0)
 assert {x:z for x,z in u.items() if z}=={a:-11,b:2+8*t,c:-26-8*t}
 assert min(d(a,n))==min(d(b,n))==1+2*t and min(d(c,n))==2+2*t
 print("EXACT UNIFORM ALIAS",t,n,m)

witness("3477567576",((-F(1,22),"3377567676",1,0),(-F(1,18),"3477477576",0,2),(F(1,22),"3377567766",1,0)),2)

# The odd-cycle counterexample lifts uniformly across half poles too.
cycle0=((tuple(map(int,"3377567676")),1,0),(tuple(map(int,"3477477576")),0,2),(tuple(map(int,"3377567766")),1,0))
A0=tuple(map(int,"3477567576"))
for t in (0,1,3,20):
 n=19+10*t
 T=tuple(x+3*t for x in A0);Q=Counter()
 coeff=(-F(1,22+8*t),-F(1,18+8*t),F(1,22+8*t))
 for c,(a,v,j) in zip(coeff,cycle0):
  s=tuple(x+3*t for x in a);R,margin=full(s,n,v,j)
  for b,q in R.items():Q[b]+=c*q
 assert {a:c for a,c in Q.items() if c and min(d(a,n))>=2+2*t}=={T:1}
 print("UNIFORM CYCLE",t,n,"lower RHS",sum(1 for a,c in Q.items() if c and a!=T))

a=tuple(map(int,"1488948951"))
R,margin=full(a,19,2,0)
dR={"".join(map(str,b)):c for b,c in R.items() if c}
assert dR=={"1488858915":-18,"1488948951":-4,"1489858914":1,"1489885284":15,"1489894194":1}
print("LAST FOUR-MINIMUM BRIDGE",sorted(dR.items()),"all-cut margin",margin)

