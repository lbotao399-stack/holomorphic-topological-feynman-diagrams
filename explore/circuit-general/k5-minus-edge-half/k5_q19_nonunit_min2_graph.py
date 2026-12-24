from itertools import product,combinations
from collections import Counter,defaultdict
from hashlib import sha256
from k5_q15_geometry import orbit,converges,INC,POS
E=tuple(combinations(range(5),2))
def d(a,n):return tuple(sum(a[i] for i in S)-n for S in INC)
def stars(n,r):
    m=(n-1)//2;h=n-4*r
    assert h>=r and h<=m
    for u in product(range(1,m+1),repeat=4):
        if sum(u)!=n+h:continue
        s=[n+r-x for x in u]
        z0=(s[0]+s[1]+s[2]-s[3])//2
        assert 2*z0==s[0]+s[1]+s[2]-s[3]
        for x,y in product(range(1,m+1),repeat=2):
            z=z0-x-y
            a=(x,y,s[0]-x-y,u[0],z,s[1]-x-z,u[1],s[2]-y-z,u[2],u[3])
            if converges(a,n):
                assert d(a,n)==(r,r,r,r,h)
                yield a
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
def run(n,r):
    h=n-4*r;pool={orbit(a) for a in stars(n,r)};H=sha256();C=Counter();W=[]
    for a in sorted(pool):
        dd=d(a,n)
        for j in range(5):
            if dd[j]!=h:continue
            for v in range(5):
                if v==j:continue
                P=rel(a,n,v,j)
                if P is None:continue
                D,R=P
                low=tuple(sorted((r-1,r,r,r,h+1)))
                assert all(tuple(sorted(d(b,n)))==low for b,c in R)
                W.append((a,v,j,D,R));C[len(R)]+=1
                H.update(repr(W[-1]).encode()+b'\n')
    done={a for a,*_ in W}
    print("STRUCTURAL",n,r,h,"domain",len(pool),"admissible",len(done),"rows",len(W),"widths",dict(C),"SHA256",H.hexdigest(),flush=True)
    if W:
        demo=min(W,key=lambda w:(len(w[-1]),w))
        print("EXAMPLE",demo,flush=True)
    return pool,done,W

def census_profile(n,p):
    m=(n-1)//2
    for u in product(range(1,m+1),repeat=4):
        if sum(u)!=n+p[4]:continue
        s=[n+r-x for r,x in zip(p,u)]
        z0=(s[0]+s[1]+s[2]-s[3])//2
        assert 2*z0==s[0]+s[1]+s[2]-s[3]
        for x,y in product(range(1,m+1),repeat=2):
            z=z0-x-y
            a=(x,y,s[0]-x-y,u[0],z,s[1]-x-z,u[1],s[2]-y-z,u[2],u[3])
            if converges(a,n):
                assert d(a,n)==p
                yield a

from collections import deque
n=19
G=defaultdict(set);A={};stat=Counter();EVID={}
for h,k in ((5,9),(6,8),(7,7)):
 profile=(1,2,2,h,k);rooted=Counter();R=set()
 for a in sorted({orbit(a) for a in census_profile(n,profile)}):
  dd=d(a,n);j=dd.index(1)
  for v in range(5):
   if dd[v]!=2:continue
   r=rel(a,n,v,j)
   if r is None:continue
   D,U=r
   O=tuple((b,c) for b,c in U if min(d(b,n))>=2);assert len(O) in (1,2)
   if len(O)==1:
    b,c=O[0]
    A.setdefault(b,(a,v,j,D,U))
    rooted[1]+=1
   else:
    (x,c),(y,z)=O;assert c==z
    edge=tuple(sorted((x,y)));R.add(edge);rooted[2]+=1
    if edge not in EVID or len(U)<len(EVID[edge][-1]):EVID[edge]=(a,v,j,D,U)
 for x,y in R:G[x].add(y);G[y].add(x)
 print("MIN2 edges",profile,dict(rooted),len(R),flush=True)
forced=set(A);done=set();odd=anchored=free=0
for a in sorted(G):
 if a in done:continue
 C={a:0};W=deque([a]);oddCycle=False
 while W:
  x=W.popleft()
  for y in sorted(G[x]):
   if y in C:
    if C[y]==C[x]:oddCycle=True
   else:
    C[y]=1-C[x];W.append(y)
 done.update(C)
 inA=bool(set(C)&A.keys())
 if oddCycle:odd+=1
 if inA:anchored+=1
 if not (oddCycle or inA):free+=1
 else:forced.update(C)
print("MIN2 graph",len(G),"anchors",len(A),"forced",len(forced),"odd comps",odd,"anchored comps",anchored,"free comps",free,flush=True)
for p in ((2,2,2,4,9),(2,2,2,5,8),(2,2,2,6,7)):
 L={orbit(a) for a in census_profile(n,p)};F=sorted(L&forced)
 body=''.join(''.join(map(str,a))+'\n' for a in F)
 print("MIN2 profile",p,"full",len(L),"forced",len(F),"SHA256",sha256(body.encode()).hexdigest(),flush=True)

tri=[]
for x in sorted(G):
 for y in sorted(G[x]):
  if y<=x:continue
  for z in sorted(G[x]&G[y]):
   if z<=y:continue
   W=[EVID[tuple(sorted(e))] for e in ((x,y),(x,z),(y,z))]
   tri.append((sum(len(w[-1]) for w in W),x,y,z,W))
print("TRIANGLES",len(tri))
if tri:print("MIN TRIANGLE",min(tri),flush=True)

