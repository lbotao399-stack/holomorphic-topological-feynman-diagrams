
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
def avail_ctx(a,v,w,dd=None):
 f,S,T=ctx[v,w]
 d=profile(a) if dd is None else dd
 return not (any(a[r]>=m for r in INC[w]) or d[w]>=m or any(a[r]<2 for r,t in S) or any(sum(a[e] for e in TES[t])<m+2 for t in T))
ONLY_LOST={(r,t):next(iter(set(E[r])-set(E[t]))) for r,t in moves}
def independent_exact_table(blob,what):
 known={}
 prior=""
 for line in blob.decode().splitlines():
  a,C,D=line.split("\t")
  assert a>prior
  prior=a
  a=tuple(map(int,a))
  assert (min(profile(a))>0 if what=="positive" else min(profile(a))==0) and converges(a,n)
  known[a]=F(C),F(D)
 return known

from array import array
from math import lcm
import struct
class Rows:
 def __init__(self):
  self.start=array("I",[0]);self.col=array("I");self.c=array("h")
 def add(self,S):
  self.col.extend(i for i,c in S);self.c.extend(c for i,c in S)
  self.start.append(len(self.col))
 def __len__(self):return len(self.start)-1
 def get(self,k):
  return zip(self.col[self.start[k]:self.start[k+1]],self.c[self.start[k]:self.start[k+1]])
def wave(A,todo,Inv,nc):
 p=q=1
 for a,b in Inv.values():p=lcm(p,a.denominator);q=lcm(q,b.denominator)
 V={i:(a.numerator*(p//a.denominator),b.numerator*(q//b.denominator)) for i,(a,b) in Inv.items()}
 wait=array('I');I=array('I');J=array('I');U=array('h');W=array('h')
 head=array('i',[-1])*nc;nextarc=array('i');XY=[];anchor={};vertices=set()
 for k in todo:
  X=[];C=[]
  for i,c in A.get(k):
   if i not in V:X.append((i,c))
   else:C.append((i,c))
  if len(X)>2:
   wait.append(k);continue
  x=y=0
  for i,c in C:
   a,b=V[i];x-=c*a;y-=c*b
  if not X:
   assert x==y==0,(k,x,y)
   continue
  wait.append(k)
  if len(X)==1:
   (i,c),=X
   Y=F(x,c),F(y,c)
   if i in anchor:assert Y==anchor[i],(k,i,Y,anchor[i])
   else:anchor[i]=Y
   vertices.add(i);continue
  (i,c),(j,d)=X
  I.append(i);J.append(j);U.append(c);W.append(d);XY.append((x,y))
  for t in (i,j):
   nextarc.append(head[t]);head[t]=len(nextarc)-1;vertices.add(t)
 del V
 seen=set();out={}
 for root in sorted(vertices):
  if root in seen:continue
  Q=[root];aff={root:(F(1),(F(0),F(0)))};R=None
  def force(c,P):
   nonlocal R
   if c:
    S=mul(1/c,P);assert R is None or S==R,(root,R,S)
    R=S
   else:assert P==(0,0),(root,P)
  for i in Q:
   a,b=aff[i]
   if i in anchor:force(a,sub(anchor[i],b))
   arc=head[i]
   while arc>=0:
    j=arc>>1
    if arc&1:t,c,d=I[j],W[j],U[j]
    else:t,c,d=J[j],U[j],W[j]
    rho=F(-c,d);x,y=XY[j]
    a1=rho*a;b1=add(mul(rho,b),(F(x,d),F(y,d)))
    if t in aff:
     a0,b0=aff[t]
     force(a0-a1,sub(b1,b0))
    else:
     aff[t]=a1,b1;Q.append(t)
    arc=nextarc[arc]
  seen.update(Q)
  if R is not None:
   for i in Q:
    a,b=aff[i];C,D=add(mul(a,R),b)
    out[i]=C/p,D/q
 return out,wait
def verify_all(A,T,Inv):
 p=q=1
 for a,b in Inv.values():p=lcm(p,a.denominator);q=lcm(q,b.denominator)
 V={i:(a.numerator*(p//a.denominator),b.numerator*(q//b.denominator)) for i,(a,b) in Inv.items()}
 for k in T:
  x=y=0
  for i,c in A.get(k):
   a,b=V[i];x+=c*a;y+=c*b
  assert x==y==0,(k,x,y)
def main():
 from pathlib import Path
 from hashlib import sha256
 import zlib,base64
 argv=sys.argv[1:];out=None
 if "--out" in argv:
  i=argv.index("--out");out=argv[i+1];argv=argv[:i]+argv[i+2:]
 PFILE=argv[0];raw=Path(PFILE).read_bytes()
 assert sha256(raw).hexdigest()=="131afeabdc234c53e1efb1285e4636da55c135b4287dfe87a27bf3ffdf38994a"
 values=independent_exact_table(raw,"positive");del raw
 assert len(values)==149925
 if argv[1]=="--from-log":
  import runpy
  runner=runpy.run_path(argv[3],run_name="_q19_direct_")
  enc=''.join(line.split()[2] for line in Path(argv[2]).read_text().splitlines() if line.startswith("RESIDUAL "))
  raw=zlib.decompress(base64.b64decode(enc,validate=True))
  assert sha256(raw).hexdigest()=="a3c65f3c6d72ae21977414efcc5a0a59242394c9a781ee7dbbd95472c4909120"
  seeds={}
  for i,line in enumerate(raw.decode().splitlines()):
   a=tuple(map(int,line));h,C=runner["context"](a);assert h==0 and min(profile(a))==0
   seeds[a]=runner["evaluate"](h,a,C[-1],runner["density"])
   if i%128==127:runner["clear"]()
 elif argv[1]=="--stdin":
  sizes=list(map(int,argv[2:]))
  seeds={}
  for k in sizes:
   dat=zlib.decompress(base64.b64decode(sys.stdin.buffer.read(k),validate=True))
   more=independent_exact_table(dat,"zero")
   assert seeds.keys().isdisjoint(more)
   seeds.update(more)
 else:
  seeds=independent_exact_table(Path(argv[1]).read_bytes(),"zero")
 assert len(seeds)==12231
 print("ACTUAL INPUT",len(values),len(seeds),flush=True)
 sig=sha256(''.join(lab(a)+'\n' for a in sorted(seeds)).encode()).hexdigest()
 assert sig=="a3c65f3c6d72ae21977414efcc5a0a59242394c9a781ee7dbbd95472c4909120"
 start=monotonic();U=domain(0);assert len(U)==116679
 assert sha256(''.join(lab(a)+'\n' for a in sorted(U)).encode()).hexdigest()=="79b567858599ea86867678400a4177322c7e79e9fb68ed46695bc5806f3adb53"
 print("ACTUAL DOMAIN",len(U),monotonic()-start,flush=True)
 values.update(seeds);M0={}
 @lru_cache(130000)
 def can(a):return orbit(a)
 for a in sorted(U):
  dd=profile(a);J=[j for j in range(5) if dd[j]==0]
  if len(J)!=1 or 1 in dd:continue
  w=J[0]
  for v in range(5):
   if v==w or not avail_ctx(a,v,w):continue
   S=tuple(terms(a,v,w));assert all(min(profile(b))>0 for b,c in S[1:])
   c0=S[0][1];assert c0
   Y=(F(0),F(0))
   for b,c in S[1:]:Y=add(Y,mul(c,values[can(b)]))
   M0[a]=mul(F(-1,c0),Y);break
 assert len(M0)==55940 and M0.keys().isdisjoint(seeds)
 values.update(M0)
 K=sorted(U-M0.keys())
 ids={a:i for i,a in enumerate(K)}
 roots=set(K)
 for a in K:
  dd=profile(a)
  for r,t in moves:
   if a[r]<2 or a[t]>=m:continue
   b=move(a,r,t)
   if dd[ONLY_LOST[r,t]]>=1 and converges(b,n):roots.add(can(b))
 assert len(roots)==142565
 print("ACTUAL BASES",len(values),len(roots),monotonic()-start,flush=True)
 # The duplicate normalized unknown projection stores only one full representative.
 # This is safe: any representative is an exact equation and all removed entries
 # are known. The selected original equation supplies its own RHS.
 rows=Rows();keys=set();all_labels=list(values)+[a for a in K if a not in seeds]
 assert len(all_labels)==266604
 oid={a:i for i,a in enumerate(all_labels)}
 Inv={oid[a]:C for a,C in values.items()}
 del values
 def alive(dd,f,S):
  return all(dd[ONLY_LOST[r,f]]>=1 and dd[ONLY_LOST[r,t]]>=1 for r,t in S)
 for j,a in enumerate(sorted(roots)):
  dd=profile(a)
  for (v,w),(f,S,T) in ctx.items():
   if not avail_ctx(a,v,w,dd) or not alive(dd,f,S):continue
   pieces=tuple(terms(a,v,w))
   if j%997==0:assert all(min(profile(b))>=0 for b,c in pieces[1:])
   R=Counter()
   for b,c in pieces:
    if c:R[oid[can(b)]]+=c
   ref=normalize({i:c for i,c in R.items() if all_labels[i] in ids})
   if ref:
    key=b"".join(struct.pack("<Ih",i,c) for i,c in ref)
    if key not in keys:
     keys.add(key);rows.add(tuple(sorted((i,c) for i,c in R.items() if c)))
  if j%20000==0:
   print("ACTUAL ROW SCAN",j,len(rows),getrusage(RUSAGE_SELF).ru_maxrss,flush=True)
   assert getrusage(RUSAGE_SELF).ru_maxrss<900000
 assert len(rows)==207021
 del roots,keys,ids,K,M0,seeds
 can.cache_clear()
 todo=array("I",range(len(rows)))
 print("COMPACT_ROWS",len(rows),len(rows.col),getrusage(RUSAGE_SELF).ru_maxrss,flush=True)
 for k in range(10):
  O,todo=wave(rows,todo,Inv,len(all_labels))
  assert Inv.keys().isdisjoint(O)
  Inv.update(O)
  print("ACTUAL WAVE",k,len(O),len(Inv),len(todo),monotonic()-start,getrusage(RUSAGE_SELF).ru_maxrss,flush=True)
  if len(Inv)==len(all_labels):break
 assert len(Inv)==len(all_labels)
 verify_all(rows,range(len(rows)),Inv)
 # Rigorous positivity uses a narrower exact Machin bracket than needed for pilot.
 def arctan(r):
  h=sum((F((-1)**i,(2*i+1)*r**(2*i+1)) for i in range(26)),F(0));return h,h+F(1,53*r**53)
 a,b=arctan(5);c,d=arctan(239);pi=(16*a-4*d,16*b-4*c)
 h=sha256()
 out=open(out,"wb") if out else None
 for a in sorted(U):
  C,D=Inv[oid[a]]
  assert min(C+p*p*D for p in pi)>0
  row=f"{lab(a)}\t{C}\t{D}\n".encode()
  h.update(row)
  if out:out.write(row)
 if out:out.close()
 assert len(U)==116679
 print("DEPTH0 FULL",len(U),h.hexdigest(),len(Inv),getrusage(RUSAGE_SELF).ru_maxrss,monotonic()-start,flush=True)
if __name__=="__main__":main()
