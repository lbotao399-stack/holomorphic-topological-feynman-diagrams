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
n=19
P,Q,R=run(19,3)
baseq={}
for a,v,j,D,R in sorted(R,key=lambda w:(len(w[-1]),w)):
    baseq.setdefault(a,(a,v,j,D,R))
def makebridges(profile,pairfields):
  W={};seen=set()
  for a in sorted({orbit(a) for a in census_profile(n,profile)}):
    dd=d(a,n);j=dd.index(2)
    for v in range(5):
      if dd[v]!=3:continue
      r=rel(a,n,v,j)
      if r is None:continue
      D,U=r
      O=[(b,c) for b,c in U if min(d(b,n))==3]
      assert len(O)==2 and O[0][1]==O[1][1]
      Z={tuple(sorted(d(b,n))):(b,c) for b,c in O}
      X,Y=(Z[k][0] for k in pairfields)
      if X not in W:W[X]={}
      t=(a,v,j,D,U)
      if Y not in W[X] or (len(U),t)<(len(W[X][Y][-1]),W[X][Y]):W[X][Y]=t
  return W
p0=(3,3,3,3,7);p1=(3,3,3,4,6);p2=(3,3,3,5,5)
B=makebridges((2,3,3,4,7),(p0,p1))
C=makebridges((2,3,3,5,6),(p1,p2))
L1={y:(baseq[x],B[x][y]) for x in sorted(B) if x in baseq for y in sorted(B[x])}
L2={z:L1[y]+(C[y][z],) for y in sorted(C) if y in L1 for z in sorted(C[y])}
print("BRIDGES",sum(map(len,B.values())),sum(map(len,C.values())), "RECOVERED",len(L1),len(L2))
for M in (L1,L2):
 if M:
    x=min(M,key=lambda b:(sum(len(t[-1]) for t in M[b]), b))
    print("WITNESS",x,M[x],flush=True)

from collections import deque
G=defaultdict(set)
for Z in (B,C):
 for a,Vs in Z.items():
  for b in Vs:G[a].add(b);G[b].add(a)
D={a:0 for a in sorted(baseq)}
K=deque(D)
while K:
 a=K.popleft()
 for b in sorted(G[a]):
  if b not in D:D[b]=D[a]+1;K.append(b)
print("ALL ANCHORED graph vertices",len(G),"forced",len(D),"depths",sorted(Counter(D.values()).items()),flush=True)
for pp in (p0,p1,p2):
 U=sorted(a for a in D if tuple(sorted(d(a,n)))==pp)
 z=''.join(''.join(map(str,a))+'\n' for a in U)
 print("ANCHORED PROFILE",pp,len(U),sha256(z.encode()).hexdigest(),flush=True)

for pp in (p0,p1,p2):
 F={orbit(a) for a in census_profile(n,pp)}
 Z=sorted(a for a in F if a not in D)
 print("MIN3 DOMAIN",pp,len(F),"missed",len(Z),"first",Z[:3],flush=True)

fixed=set(D);recovered=[]
domain={orbit(a) for pp in (p0,p1,p2) for a in census_profile(n,pp)}
W=domain-fixed
def move(a,d,e):
 b=list(a);b[d]-=1;b[e]+=1;return tuple(b)
moves=tuple((x,y) for x,E1 in enumerate(E) for y,E2 in enumerate(E) if x!=y and set(E1)&set(E2))
roots=set(W)
for a in sorted(W):
 for r,u in moves:
  s=move(a,r,u)
  if converges(s,n):roots.add(orbit(s))
assert len(roots)<12000
R=[]
for a in sorted(roots):
 for v in range(5):
  for j in range(5):
   if v==j:continue
   r=rel(a,n,v,j)
   if r is None:continue
   d0,Ps=r;c=Counter(dict(Ps));c[a]+=d0
   X={x:w for x,w in c.items() if w and min(d(x,n))>=3}
   if len(X)>0 and set(X)<=domain:R.append(((a,v,j,d0,Ps),X))
print("SMALL residual closure",len(roots),len(R),flush=True)
for wave in range(7):
 S={}
 for t,X in R:
  Q=[a for a in X if a not in fixed]
  if len(Q)==1:S.setdefault(Q[0],t)
 if not S:break
 for a,t in sorted(S.items()):
  if a==tuple(map(int,"1489894194")):print("LAST P0",wave,t,flush=True)
 fixed.update(S);recovered.append(len(S))
 print("RESIDUAL closure wave",wave,len(S),Counter(tuple(sorted(d(a,n))) for a in S),flush=True)
print("FINAL MIN3",len(fixed),len(domain-fixed),recovered,flush=True)

left=sorted(domain-fixed)
G={tuple((a,X[a]) for a in left if a in X) for s,X in R}
print("LAST TWO",["".join(map(str,a)) for a in left],"projected nonzero rows",sorted(r for r in G if r),flush=True)
for depth,pp in enumerate((p0,p1,p2)):
 witnesses=sorted(a for a in fixed if tuple(sorted(d(a,n)))==pp)
 body=''.join(''.join(map(str,a))+'\n' for a in witnesses)
 print("FINAL PROFILE",pp,len(witnesses),sha256(body.encode()).hexdigest(),flush=True)

assert len(fixed)==3246 and len(domain)==3248
assert set(left)=={tuple(map(int,x)) for x in ("1399939914","2299929924")}
assert all(all(sum(a[e]==9 for e in star)==2 for star in INC) for a in left)

