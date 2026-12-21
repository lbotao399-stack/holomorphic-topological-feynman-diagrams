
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

from functools import lru_cache
from fractions import Fraction as F
from collections import defaultdict
from resource import getrusage,RUSAGE_SELF
from math import gcd
from time import monotonic
from itertools import combinations
import sys
from k5_q15_geometry import INC,POS
E=tuple(combinations(range(5),2))
TRI=tuple(combinations(range(5),3));TI={t:i for i,t in enumerate(TRI)}
TES=tuple(tuple(POS[e] for e in combinations(t,2)) for t in TRI)
ctx={}
for v in range(5):
 for j in range(5):
  if j==v:continue
  K=[i for i in range(5) if i not in (j,v)]
  J={(i,k):POS[tuple(sorted((i,k)))] for i in (v,j) for k in (v,j,*K) if i!=k}
  ctx[v,j]=(J[v,j],tuple((J[v,k],J[j,k]) for k in K),tuple(TI[tuple(sorted((v,*Z)))] for Z in combinations(K,2)))

moves=tuple((r,u) for r,e in enumerate(E) for u,f in enumerate(E) if r!=u and set(e)&set(f))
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
def normalize(Q):
 S=sorted((a,c) for a,c in Q.items() if c)
 if not S:return ()
 g=gcd(*(x for a,x in S))*(1 if S[0][1]>0 else -1)
 return tuple((a,x//g) for a,x in S)
"""Recover exact two-column values from one sparse affine peel wave.
Input equations use coordinates (label, rational coefficient) and a rational
pair on the right, with all previously solved labels already substituted.
All acceptance and compatibility decisions are in Q, independently per column.
"""
from collections import defaultdict,deque
from fractions import Fraction as F

def add(U,V):return tuple(a+b for a,b in zip(U,V))
def sub(U,V):return tuple(a-b for a,b in zip(U,V))
def mul(c,V):return tuple(c*b for b in V)

def recover(equations):
    graph=defaultdict(list);anchor={};constant=(F(0),F(0))
    for S,Y in equations:
        # Input order fixes deterministic traversal; duplicate labels must have
        # been combined. Ignore rows with >2 unknowns at this wave.
        assert len({a for a,b in S})==len(S) and all(b for a,b in S)
        S=tuple((a,F(b)) for a,b in S)
        if len(S)==0:
            assert Y==constant
        elif len(S)==1:
            (a,b),=S
            Z=mul(1/b,Y)
            assert a not in anchor or anchor[a]==Z
            anchor[a]=Z
        elif len(S)==2:
            (i,a),(j,b)=S
            graph[i].append((j,-a/b,mul(1/b,Y)))
            graph[j].append((i,-b/a,mul(1/a,Y)))
    out={};seen=set()
    for root in sorted(set(graph)|set(anchor)):
        if root in seen:continue
        aff={root:(F(1),constant)};Q=[root];r=None
        def force(C,Y):
            nonlocal r
            if not C:
                assert Y==constant
                return
            x=mul(1/C,Y)
            assert r is None or x==r
            r=x
        for i in Q:
            a,b=aff[i]
            if i in anchor:force(a,sub(anchor[i],b))
            for j,c,d in graph[i]:
                new=(c*a,add(mul(c,b),d))
                if j not in aff:
                    aff[j]=new;Q.append(j)
                else:
                    a0,b0=aff[j]
                    force(a0-new[0],sub(new[1],b0))
        seen.update(Q)
        if r is not None:
            for i in Q:
                a,b=aff[i];out[i]=add(mul(a,r),b)
    return out


def lab(a):return ''.join(map(str,a))
def terms(a,v,w):
 f,S,T=ctx[v,w]
 assert a[f]<m and profile(a)[w]<m
 assert not any(a[r]<2 or a[t]>=m for r,t in S)
 assert not any(sum(a[e] for e in TES[t])<m+2 for t in T)
 yield a,-3*n+4*a[f]+2*sum(a[r] for r,t in S)
 for r,t in S:
  for q,s in ((f,-1),(t,1)):
   yield move(a,r,q),s*(n-2*a[q]-2)
def avail_ctx(a,v,w):
 f,S,T=ctx[v,w]
 return not (any(a[r]>=m for r in INC[w]) or profile(a)[w]>=m or any(a[r]<2 for r,t in S) or any(sum(a[e] for e in TES[t])<m+2 for t in T))

from pathlib import Path
def read_table(path):
 out={}
 for line in Path(path).read_text().splitlines():
  a,C,D=line.split("\t");a=tuple(map(int,a))
  assert a not in out and converges(a,n)
  out[a]=F(C),F(D)
 return out
def deficit(a):return -min(profile(a))
@lru_cache(140000)
def can(a):return orbit(a)

from k5_q19_depth0_compact_actual_pair_reconstruction import Rows,wave,verify_all
from array import array
from struct import pack
def run(k,U,base,seeds):
 own={a:W for a,W in seeds.items() if a in U}
 expected={1:(103613,14185,70471,4350,80507,36310),2:(77417,12089,55793,1131,44383,19686)}[k]
 assert len(U)==expected[0]
 alt={a for a in U if any(-k<x<=0 for x in profile(a))}
 assert len(alt)==expected[1] and alt<=own.keys()
 initial=dict(own)
 for a in sorted(U-alt):
  dd=profile(a)
  if dd.count(-k)!=1 or -k+1 in dd:continue
  w=dd.index(-k)
  for v in range(5):
   if v==w or not avail_ctx(a,v,w):continue
   S=tuple(terms(a,v,w))
   assert all(deficit(b)<k for b,c in S[1:])
   Y=(F(0),F(0))
   for b,c in S[1:]:Y=sub(Y,mul(c,base[can(b)]))
   assert a not in initial
   initial[a]=mul(F(1,S[0][1]),Y)
   break
 assert len(initial)==sum(expected[1:4])
 K=sorted(U-(initial.keys()-own.keys())-alt)
 ids=set(K);roots=set(K)
 for a in K:
  for r,t in moves:
   if a[r]<2 or a[t]>=m:continue
   b=move(a,r,t)
   if deficit(b)<=k and converges(b,n):roots.add(can(b))
 assert len(roots)==expected[4]
 all_labels=list(base)+sorted(U)
 oid={a:i for i,a in enumerate(all_labels)}
 Inv={oid[a]:P for a,P in base.items()}
 Inv.update({oid[a]:P for a,P in initial.items()})
 rows=Rows();keys=set()
 for a in sorted(roots):
  for (v,w) in ctx:
   if not avail_ctx(a,v,w):continue
   pieces=tuple(terms(a,v,w))
   if any(deficit(b)>k for b,c in pieces[1:]):continue
   S=Counter()
   for b,c in pieces:
    if c:S[can(b)]+=c
   ref=normalize({t:c for t,c in S.items() if t in ids})
   if ref:
    b=b"".join(pack("<Ih",oid[t],c) for t,c in ref)
    if b not in keys:
     keys.add(b);rows.add(tuple(sorted((oid[t],c) for t,c in S.items() if c)))
 assert len(rows)==expected[5]
 print("ACTUAL SHALLOW ORIGINAL ROWS",k,len(U),len(rows),getrusage(RUSAGE_SELF).ru_maxrss,flush=True)
 del keys,roots,initial
 can.cache_clear()
 T=array("I",range(len(rows)))
 for j in range(10):
  O,T=wave(rows,T,Inv,len(all_labels))
  assert Inv.keys().isdisjoint(O)
  Inv.update(O)
  print("ACTUAL SHALLOW WAVE",k,j,len(O),len(Inv),getrusage(RUSAGE_SELF).ru_maxrss,flush=True)
  if len(Inv)==len(all_labels):break
 assert len(Inv)==len(all_labels)
 verify_all(rows,range(len(rows)),Inv)
 return {a:Inv[oid[a]] for a in U}
def dump(k,T,out):
 from hashlib import sha256
 h=sha256();f=None if not out else open(Path(out)/f"depth{k}.tsv","wb")
 def atan(r):
  z=sum((F((-1)**i,(2*i+1)*r**(2*i+1)) for i in range(24)),F(0));return z,z+F(1,49*r**49)
 a,b=atan(5);c,d=atan(239);P=(16*a-4*d,16*b-4*c)
 for a,(C,D) in sorted(T.items()):
  assert min(C+p*p*D for p in P)>0
  b=f"{lab(a)}\t{C}\t{D}\n".encode();h.update(b)
  if f:f.write(b)
 if f:f.close()
 print("SHALLOW ACTUAL",k,len(T),h.hexdigest(),getrusage(RUSAGE_SELF).ru_maxrss,flush=True)
def main():
 argv=sys.argv[1:];out=None
 if "--out-dir" in argv:
  j=argv.index("--out-dir");out=argv[j+1];argv=argv[:j]+argv[j+2:]
 p,z,*sources=argv
 raw=Path(p).read_bytes()
 assert sha256(raw).hexdigest()=="131afeabdc234c53e1efb1285e4636da55c135b4287dfe87a27bf3ffdf38994a"
 assert sha256(Path(z).read_bytes()).hexdigest()=="357d031efeaa87aa30665eef04f9925626adc1cf7d71b60227bac47af23016b6"
 base=read_table(p);Z=read_table(z);seeds={}
 assert len(base)==149925 and len(Z)==116679 and base.keys().isdisjoint(Z)
 base.update(Z);del Z
 for p in sources:
  S=read_table(p)
  if len(S)==43986:
   assert sha256(Path(p).read_bytes()).hexdigest()=="f7de0c1dc34694cceb063375907d3e126bedafa3fab07c952914afe8b46f9c6b"
   S={a:W for a,W in S.items() if deficit(a)>0}
  assert seeds.keys().isdisjoint(S)
  seeds.update(S)
 print("SHALLOW INPUT",len(base),len(seeds),flush=True)
 assert len(seeds)==31755
 for k in (1,2):
  U=domain(k);print("SHALLOW DOMAIN",k,len(U),flush=True)
  C=run(k,U,base,seeds);dump(k,C,out);base.update(C);can.cache_clear()
 assert len(base)==447634
if __name__=="__main__":main()
