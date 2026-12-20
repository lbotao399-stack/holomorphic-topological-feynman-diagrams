from itertools import combinations,permutations
from fractions import Fraction

def parity(p):
    return (-1)**sum(p[i]>p[j] for i in range(len(p)) for j in range(i+1,len(p)))
def cycle_lengths(p):
    unseen=set(range(len(p))); out=[]
    while unseen:
        j=min(unseen); n=0
        while j in unseen:
            unseen.remove(j); n+=1; j=p[j]
        out.append(n)
    return out
def red_sym(cycles,d):
    a=[1]+[0]*d
    for c in cycles:
        for j in range(c,d+1): a[j]+=a[j-c]
    return a[d]-(a[d-1] if d else 0)
def enum(n):
    pairs=list(combinations(range(n),2))
    pos={e:i for i,e in enumerate(pairs)}
    maps=[(p,tuple(pos[tuple(sorted((p[u],p[v])))] for u,v in pairs)) for p in permutations(range(n))]
    subs=[(2*k-3,sum(1<<pos[e] for e in combinations(S,2)))
          for k in range(2,n) for S in combinations(range(n),k)]
    seen=set()
    out=[]
    for inds in combinations(range(len(pairs)),2*n-3):
        b=sum(1<<i for i in inds)
        if b in seen or any((b&mask).bit_count()>cap for cap,mask in subs): continue
        aut=[]
        for p,m in maps:
            mapped=tuple(m[j] for j in inds)
            bm=sum(1<<i for i in mapped)
            seen.add(bm)
            if bm==b:
                aut.append((parity(mapped),cycle_lengths(p)))
        d=n-2
        mult=Fraction(sum(s*red_sym(c,d) for s,c in aut),len(aut))
        assert mult.denominator==1 and mult>=0
        E=[pairs[j] for j in inds]
        deg=tuple(sorted(sum(j in e for e in E) for j in range(n)))
        out.append((len(aut),mult.numerator,E,deg))
    return sorted(out)

def cell_partition(n,E):
    adj=[set() for _ in range(n)]
    for a,b in E: adj[a].add(b); adj[b].add(a)
    c=tuple(map(len,adj))
    while True:
        sig=[(c[v],tuple(sorted(c[w] for w in adj[v]))) for v in range(n)]
        ids={key:i for i,key in enumerate(sorted(set(sig)))}
        d=tuple(ids[s] for s in sig)
        if d==c: break
        c=d
    return [tuple(v for v in range(n) if c[v]==i) for i in sorted(set(c))]
def canonical(n,E):
    E=tuple(sorted(tuple(sorted(e)) for e in E))
    cells=cell_partition(n,E)
    best=None
    for blocks in product(*(tuple(permutations(C)) for C in cells)):
        order=tuple(v for C in blocks for v in C)
        p=[0]*n
        for new,old in enumerate(order): p[old]=new
        mapped=tuple(sorted(tuple(sorted((p[x],p[y]))) for x,y in E))
        if best is None or mapped<best: best=mapped
    return best
def autmult(n,E):
    cells=cell_partition(n,E)
    pos={e:i for i,e in enumerate(E)}
    t=[]
    for blocks in product(*(tuple(permutations(C)) for C in cells)):
        p=list(range(n))
        for C,D in zip(cells,blocks):
            for u,v in zip(C,D): p[u]=v
        maps=[tuple(sorted((p[x],p[y]))) for x,y in E]
        if all(e in pos for e in maps):
            t.append((parity([pos[e] for e in maps]),cycle_lengths(p)))
    q=Fraction(sum(s*red_sym(c,n-2) for s,c in t),len(t))
    assert q.denominator==1 and q>=0
    return len(t),q.numerator
from itertools import product
G={((0,1),)}
for n in range(3,9):
    H=set()
    t=n-1
    for E in G:
        for a,b in combinations(range(t),2):
            H.add(canonical(n,(*E,(a,t),(b,t))))
        for a,b in E:
            F=tuple(e for e in E if e!=(a,b))
            for c in range(t):
                if c!=a and c!=b: H.add(canonical(n,(*F,(a,t),(b,t),(c,t))))
    G=H
    print("n",n,"classes",len(G),flush=True)

from collections import Counter
cores = sorted(E for E in G if min(sum(v in q for q in E) for v in range(8))>=3)
C=set(cores)
print("CORES",len(C),Counter(tuple(sorted(sum(v in e for e in E) for v in range(8))) for E in C),flush=True)
print("CORE_JET_DIMENSIONS",sum(autmult(8,E)[1] for E in C),Counter(len(list(permutations(range(0)))) if False else autmult(8,E)[0] for E in C),flush=True)
AA=set()
for E in cores:
 for v in range(8):
  N=sorted(b if a==v else a for a,b in E if v in (a,b))
  for k in range(2,len(N)-1):
   for S in combinations(N,k):
    SS=set(S)
    V=[tuple(sorted((8,b if a==v else a))) if v in (a,b) and (b if a==v else a) in SS else (a,b) for a,b in E]
    AA.add(canonical(9,V+[(v,8)]))
def con(E,f):
 a,b=f
 p=[a if x==b else x for x in range(9)]
 p=[x-(x>b) for x in p]
 F=tuple(sorted(tuple(sorted((p[u],p[v]))) for u,v in E if (u,v)!=f))
 if len(set(F))!=13:return
 W=canonical(8,F)
 if W in C:return W

def canmap(n,E):
    E=tuple(sorted(tuple(sorted(e)) for e in E))
    cells=cell_partition(n,E)
    best=None
    for blocks in product(*(tuple(permutations(C)) for C in cells)):
        order=tuple(v for C in blocks for v in C)
        p=[0]*n
        for new,old in enumerate(order):p[old]=new
        mapped=tuple(sorted(tuple(sorted((p[x],p[y]))) for x,y in E))
        if best is None or mapped<best: best=mapped; bp=tuple(p)
    return best,bp
def grow(G,n):
    H=set();t=n-1
    for E in G:
        for a,b in combinations(range(t),2):H.add(canonical(n,(*E,(a,t),(b,t))))
        for a,b in E:
            F=tuple(e for e in E if e!=(a,b))
            for c in range(t):
                if c!=a and c!=b:H.add(canonical(n,(*F,(a,t),(b,t),(c,t))))
    return H
def autos(n,E):
    cells=cell_partition(n,E)
    pos={e:i for i,e in enumerate(E)}
    for blocks in product(*(tuple(permutations(C)) for C in cells)):
        p=list(range(n))
        for C,D in zip(cells,blocks):
            for u,v in zip(C,D):p[u]=v
        maps=[tuple(sorted((p[x],p[y]))) for x,y in E]
        if all(e in pos for e in maps): yield p,parity([pos[e] for e in maps])
def wedge_order(actual,desired):
    d={tuple(sorted(e)):i for i,e in enumerate(desired)}
    return parity([d[tuple(sorted(e))] for e in actual])

from collections import defaultdict,Counter

from collections import defaultdict,Counter
C=set(G)
AA=set()
for E in G:
 for v in range(8):
  N=sorted(b if a==v else a for a,b in E if v in (a,b))
  for k in range(1,len(N)):
   for S in combinations(N,k):
    SS=set(S)
    V=[tuple(sorted((8,b if a==v else a))) if v in (a,b) and (b if a==v else a) in SS else (a,b) for a,b in E]
    AA.add(canonical(9,V+[(v,8)]))
print("global split",len(AA),flush=True)
def folds(E):
 for f in E:
    a,b=f;p=[a if x==b else x for x in range(9)];p=[x-(x>b) for x in p]
    oo=[(p[u],p[v]) for u,v in E if (u,v)!=f]
    if len({tuple(sorted(e)) for e in oo})!=13:continue
    F,q=canmap(8,oo)
    if F not in C:continue
    pp=[q[w] for w in p]
    sg=(-1)**E.index(f)*wedge_order([(q[u],q[v]) for u,v in oo],F)
    yield f,F,pp,sg
M={};off=0
for F in sorted(G):
 req={v for v in range(8) if sum(v in e for e in F)==2}
 U={z for z in combinations(range(8),6) if req<=set(z)}; group=list(autos(8,F)); MM={}
 while U:
    z=min(U); mp={}
    for p,s in group:
      z1=tuple(sorted(p[i] for i in z));mp.setdefault(z1,set()).add(s)
    U-=mp.keys()
    if any(len(v)>1 for v in mp.values()):continue
    MM[off]={z1:next(iter(v)) for z1,v in mp.items()}
    off+=1
 M[F]=MM
print("GLOBAL VARS",off,"CORE",sum(len(M[E]) for E in cores),flush=True)
rows=[]
for E in sorted(AA):
    Mrow=defaultdict(Counter)
    for f,F,p,sg in folds(E):
      un={i:tuple(v for v in range(9) if p[v]==i) for i in range(8)}
      for i,d in M[F].items():
        for z,sg0 in d.items():
          for ww in product(*(un[j] for j in z)):Mrow[tuple(sorted(ww))][i]+=sg*sg0
    rows.extend(Mrow.values())
print("SQUAREROWS",len(rows),flush=True)


from math import gcd
corecols={v for E in cores for v in M[E]}
order=sorted(set(range(off))-corecols)+sorted(corecols)
inv={v:i for i,v in enumerate(order)}
def exact(raws):
    B={};sing=set()
    for raw in sorted(raws,key=len):
        z={j:x for j,x in raw.items() if x and j not in sing}
        r={j:Fraction(x) for j,x in z.items()}
        while r:
            k=min(r)
            if k in sing:
                r.pop(k);continue
            if k not in B:
                if len(r)==1:B[k]={k:Fraction(1)};sing.add(k)
                else:
                    a=r[k];B[k]={j:x/a for j,x in r.items()}
                break
            a=r[k]
            for j,x in B[k].items():
                v=r.get(j,0)-a*x
                if v:r[j]=v
                else:r.pop(j,None)
    return B
A=[{inv[j]:x for j,x in raw.items() if x} for raw in rows]
B=exact(A)
bc=sum(order[k] in corecols for k in B)
print("GLOBAL EXACT",len(B),"NULL",off-len(B),"TERMS",sum(map(len,B.values())),"CORE CONSTRAINTS",bc,"CORE PROJ FREE",len(corecols)-bc,flush=True)
Z=exact([{j:x for j,x in raw.items() if j in corecols and x} for raw in rows])
print("ZERO EAR RANK",len(Z),"CORE ONLY NULL",len(corecols)-len(Z),flush=True)

from collections import defaultdict,Counter
import json,hashlib
freelist=sorted(set(range(off))-B.keys())
kern=[]
for free in freelist:
 R={free:Fraction(1)}
 for k,v in sorted(B.items(),reverse=True):
    a=-sum(x*R.get(j,0) for j,x in v.items() if j!=k)
    if a:R[k]=a
 kern.append({order[j]:v for j,v in R.items()})
jrows=defaultdict(dict)
for q,R in enumerate(kern):
 for k,v in R.items():jrows[k][q]=v
def put(d,r,c):
 for i,v in r.items():
   a=d.get(i,0)+c*v
   if a:d[i]=a
   elif i in d:del d[i]
CAND={}
for F,OD in M.items():
 RR=defaultdict(dict)
 for k,d in OD.items():
  rr=jrows[k]
  if not rr:continue
  for z,s in d.items():
   if 7 not in z:put(RR[z],rr,s)
   else:
    zm=tuple(i for i in z if i!=7)
    for j in range(7):put(RR[tuple(sorted(zm+(j,)))],rr,-s)
 CAND[F]={w:r for w,r in RR.items() if r}
def reduce(r,B):
 r=r.copy()
 while r:
    j=min(r);q=r[j]
    if j not in B:return r
    put(r,B[j],-q)
 return r
def get_local(F,B,cap=999):
 ans=B.copy();take=[]
 for m,row in sorted(CAND[F].items()):
    R=reduce(row,ans)
    if R:
      i=min(R);ans[i]={k:v/R[i] for k,v in R.items()}
      take.append(m)
      if len(take)==cap:break
 return ans,take
Q={};targets=[]
for phase,eligible,end in [('ears',set(G)-set(cores),50)]:
 while len(Q)<end:
    tab=[]
    for F in sorted(eligible):
       if len(CAND[F])<=0:continue
       qp,mon=get_local(F,Q)
       if mon:tab.append((-len(mon),min(sum(v in e for e in F) for v in range(8)),-sum(sum(v in e for e in F)==2 for v in range(8)),F,mon,qp))
    assert tab
    gain,md,nc,F,mon,qp=min(tab,key=lambda x:x[:-2])
    eligible.remove(F);Q=qp
    targets.append([",".join(str(a)+str(b) for a,b in F),["".join(map(str,w)) for w in mon]])
    print("TARGET",phase,len(Q),nc,targets[-1],flush=True)
assert len(Q)==50
data=json.dumps(targets,separators=(",",":"))
print("TARGET DIGEST",hashlib.sha256(data.encode()).hexdigest(),flush=True)
print("ALLTARGETS",data,flush=True)
