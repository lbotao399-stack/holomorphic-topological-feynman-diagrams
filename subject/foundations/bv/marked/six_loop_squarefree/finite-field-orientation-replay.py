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


import random,hashlib,json
def parity_cycles(p):
 seen=set();cycles=0
 for i in range(len(p)):
    if i in seen:continue
    cycles+=1
    while i not in seen:
       seen.add(i);i=p[i]
 return (-1)**(len(p)-cycles)
def eperm(actual,desired):
 pos={tuple(sorted(e)):i for i,e in enumerate(desired)}
 return parity_cycles([pos[tuple(sorted(e))] for e in actual])
rng=random.Random(722)
checks=0
for E in rng.sample(sorted(AA),128):
    pr=list(range(9));rng.shuffle(pr)
    F0=tuple(sorted(tuple(sorted((pr[a],pr[b]))) for a,b in E))
    chi=eperm([(pr[a],pr[b]) for a,b in E],F0)
    fold1={f:(C,p,sg) for f,C,p,sg in folds(F0)}
    for f,F,p,sg in folds(E):
       ff=tuple(sorted(pr[i] for i in f))
       FF,pp,s2=fold1[ff]
       assert FF==F
       q=[None]*8
       for v in range(9):
          a,b=p[v],pp[pr[v]]
          assert q[a] in (None,b)
          q[a]=b
       assert sorted(q)==list(range(8))
       chiQ=eperm([(q[a],q[b]) for a,b in F],F)
       assert s2*chiQ==sg*chi
       checks+=1
print("ORIENT_RELABEL",checks,flush=True)
def raw_fold(n,E,f):
 a,b=f;p=[a if x==b else x for x in range(n)];p=[x-(x>b) for x in p]
 rest=[(p[u],p[v]) for u,v in E if (u,v)!=f]
 if len({tuple(sorted(e)) for e in rest})!=2*(n-1)-3:return
 F,p2=canmap(n-1,rest)
 if F not in grow(grow({((0,1),)},3),4):return
 sign=(-1)**E.index(f)*eperm([(p2[u],p2[v]) for u,v in rest],F)
 return F,[p2[x] for x in p],sign
C4=grow(grow({((0,1),)},3),4);HH=set()
for F in C4:
 for v in range(4):
  neigh=[b if a==v else a for a,b in F if v in (a,b)]
  for j in neigh:
   X=list(F);X.remove(tuple(sorted((v,j))));X.extend(((v,4),(j,4)))
   HH.add(canonical(5,X))
s4=0
for E in sorted(HH):
 for t in range(25):
    z=[rng.randrange(1013) for _ in range(4)];z.append(-sum(z)%1013)
    tot=0
    for f in E:
       res=raw_fold(5,E,f)
       if res is None:continue
       F,p,sg=res
       low=[v for v in range(4) if sum(v in ed for ed in F)==2]
       # pair-block factor 2 and known normalized diamond coefficient 2/3;
       # check orientation of diamond against central-edge/path buffer order
       hi=[v for v in range(4) if v not in low]
       a,b=hi;desired=[(b,a)]+[(x,y) for c in low for x,y in ((c,a),(b,c))]
       L=[sum(z[i] for i in range(5) if p[i]==j) for j in range(4)]
       tot+=sg*eperm(desired,F)*L[low[0]]*L[low[1]]
    assert tot%1013==0
    s4+=1
print("ORIENT_DIAMOND",s4,flush=True)
# sparse modular rank with natural ear pivots before closed-core pivots
PP=1013
corecols={v for E in cores for v in M[E]}
# Earlier pivot columns are ear variables; any ultimately core-pivoted rows
# represent constraints after quotienting out the ear variables.
order=sorted(set(range(off))-corecols,reverse=True)+sorted(corecols,reverse=True)
inv={v:i for i,v in enumerate(order)}
B={};rows.sort(key=lambda x:len(x))
for count,raw in enumerate(rows):
 r={inv[j]:x%PP for j,x in raw.items() if x%PP}
 while r:
    k=min(r)
    if k not in B:
      z=pow(r[k],-1,PP)
      B[k]={i:(x*z)%PP for i,x in r.items()};break
    u=r[k]
    for i,x in B[k].items():
      a=(r.get(i,0)-u*x)%PP
      if a:r[i]=a
      else:r.pop(i,None)
 if count and count%100000==0:print("GLOBAL STEP",count,len(B),"pivot terms",sum(map(len,B.values())),flush=True)
bc=sum(order[k] in corecols for k in B)
print("GLOBAL RANK",len(B),"NULL",off-len(B),"CORE CONSTRAINTS",bc,"CORE PROJ FREE",len(corecols)-bc,flush=True)

TR=[["01,02,13,15,25,26,36,37,45,46,47,57,67",["001345","001346","001356","001456","003456","013456"]],["01,02,13,16,26,27,34,37,45,47,56,57,67",["001345","001346","001356","001456","003456","013456"]],["01,05,12,16,23,25,34,37,46,47,56,57,67",["001234","001236","001246","001346","002346","012346"]],["01,05,12,16,23,27,34,36,45,47,56,57,67",["001234","001236","001246","001346","002346","012346"]],["05,06,12,15,16,25,27,34,35,37,46,47,67",["001234","001235","001245","001345","002345","012345"]],["01,05,12,16,25,27,34,36,37,46,47,56,57",["001234","001346","002346","012346"]],["01,07,12,14,23,26,35,37,46,47,56,57,67",["002345","002346","002456","003456"]],["06,07,12,14,16,23,27,35,37,46,47,56,57",["001234","001235","002345"]],["01,05,12,13,25,26,36,37,45,46,47,57,67",["001246","001346"]],["05,06,12,13,15,24,27,35,37,46,47,56,67",["001245","001345"]],["01,02,13,14,25,27,36,37,46,47,56,57,67",["001356"]],["01,02,13,15,24,25,36,37,46,47,56,57,67",["001345"]],["01,02,13,17,25,26,35,36,45,46,47,57,67",["001456"]],["01,02,13,17,26,27,36,37,45,46,47,56,57",["001456"]],["01,02,15,16,25,27,35,36,37,45,46,47,67",["001356"]]]
K=[]
for free in sorted(set(range(off))-B.keys()):
 d={free:1}
 for k,v in sorted(B.items(),reverse=True):
   y=-sum(x*d.get(j,0) for j,x in v.items() if j!=k)%PP
   if y:d[k]=y
 K.append({order[k]:x for k,x in d.items()})
assert len(K)==50
def coef(mon,r):
 ans=0
 for a,c in r.items():
   if 7 not in a:ans+=int(a==mon)*c
   else:
    b=tuple(v for v in a if v!=7)
    for j in range(7):
      if tuple(sorted(b+(j,)))==mon:ans-=c
 return ans%PP
PPiv={}
for st,mons in TR:
  F=tuple(tuple(map(int,f)) for f in st.split(','))
  for m in mons:
   mon=tuple(map(int,m)); rr={}
   for i,V in enumerate(K):
     z=sum(coef(mon,d)*V.get(c,0) for c,d in M[F].items())%PP
     if z:rr[i]=z
   while rr:
     k=min(rr)
     if k not in PPiv:
       r=pow(rr[k],-1,PP);PPiv[k]={j:z*r%PP for j,z in rr.items()};break
     r=rr[k]
     for i,z in PPiv[k].items():
       w=(rr.get(i,0)-r*z)%PP
       if w:rr[i]=w
       else:rr.pop(i,None)
assert len(PPiv)==50
print("FINITE_FIELD_TARGET_RANK",len(PPiv),flush=True)
