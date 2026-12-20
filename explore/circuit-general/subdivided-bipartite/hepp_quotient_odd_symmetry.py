"""Exact flacet candidates for the global projected-frame boundary reduction."""
from collections import Counter

def graph(duplicate=False):
    fam=((0,2,3),(1,2,3),(0,2,3),(1,2,3)) if duplicate else ((0,1,2),(0,1,3),(0,2,3),(1,2,3))
    seed=((0,1),)+tuple((fam[j][i],4+j) for i in range(3) for j in range(4))
    extra=tuple((i,j) for j in (8,9) for i in range(4))
    C=seed+extra
    S=(13,14,17,18)
    E=(C[0],)+tuple(e for j,k in enumerate(S) for e in ((C[k][0],10+j),(10+j,C[k][1])))+tuple(C[e] for e in range(1,len(C)) if e not in S)
    return E

def mconn(edges):
    """Connected cycle matroid (loops and bridges singleton components)."""
    m=len(edges)
    if m<=1:return m==1
    if any(i==j for i,j in edges):return False
    V=set(v for e in edges for v in e); nb={i:set() for i in V}
    for i,j in edges:
        nb[i].add(j);nb[j].add(i)
    def conn(rem=None):
        S=V-{rem};a=next(iter(S));seen={a};work=[a]
        while work:
            for b in nb[work.pop()]:
                if b in S and b not in seen:
                    seen.add(b);work.append(b)
        return seen==S
    return conn() and all(conn(v) for v in V)

def candidates(E):
    n=max(max(e) for e in E)+1;N=len(E)
    kept=set(); trials=0
    for mask in range(1,(1<<n)-1):
        ins=tuple(j for j,(a,b) in enumerate(E) if (mask>>a&1) and (mask>>b&1))
        if not ins:continue
        W={v for e in ins for v in E[e]}
        if sum(1<<v for v in W)!=mask:continue
        ein=[E[e] for e in ins]
        if not mconn(ein):continue
        trials+=1
        C=[tuple(-1 if (mask>>a&1) else a for a in e) for j,e in enumerate(E) if j not in ins]
        if mconn(C):kept.add(ins)
    for j in range(N):
        S=tuple(i for i in range(N) if i!=j)
        if mconn([E[i] for i in S]):kept.add(S)
    return kept,trials


from itertools import permutations, product

def collapse(E,T):
 P=list(range(max(max(e) for e in E)+1))
 def f(a):
  while P[a]!=a:a=P[a]
  return a
 for i in T:
  a,b=E[i];P[f(a)]=f(b)
 groups={}
 for a in range(len(P)):groups.setdefault(f(a),[]).append(a)
 col={a:(tuple(v for v in g if v in range(4)),sum(v in range(10,14) for v in g)) for a,g in groups.items()}
 return tuple(tuple(sorted(f(a) for a in e)) for i,e in enumerate(E) if i not in T),col

def find_odd(E,c,marked=()):
 marked=set(marked)
 for i,e in enumerate(E):
  for j in range(i+1,len(E)):
   if E[j]==e and ((i in marked)==(j in marked)):
    return 'parallel', (i,j)
 N={a:[] for a in c}
 for i,(a,b) in enumerate(E):N[a].append((b,i in marked));N[b].append((a,i in marked))
 while True:
  old=len(set(c.values()))
  cc={a:(c[a],tuple(sorted((c[b],w) for b,w in N[a]))) for a in c}
  ind={t:i for i,t in enumerate(sorted(set(cc.values())))}
  c={a:ind[t] for a,t in cc.items()}
  if len(ind)==old:break
 cl=[[a for a,j in sorted(c.items()) if j==i] for i in sorted(set(c.values()))]
 ind={(e,i in marked):i for i,e in enumerate(E)}
 for ps in product(*(permutations(x) for x in cl)):
  P={a:b for ca,cb in zip(cl,ps) for a,b in zip(ca,cb)}
  try:Q=[ind[(tuple(sorted(P[a] for a in e)),i in marked)] for i,e in enumerate(E)]
  except KeyError:continue
  if sum(Q[i]>Q[j] for i in range(len(Q)) for j in range(i+1,len(Q)))%2:
   return 'vertices',tuple((a,b) for a,b in sorted(P.items()) if a!=b)
 return None
E=graph(False)
removed=[]
for i,e in enumerate(E):
 T=(i,)
 Es,C=collapse(E,T)
 witness=find_odd(Es,C)
 if witness:
  removed.append(i)
  print(i,e,witness)
T=(0,9,10,13,14)
Es,C=collapse(E,T)
w=find_odd(Es,C,tuple([i for i in range(len(E)) if i not in T].index(j) for j in (17,18)))
assert tuple(removed)==(0,9,10,13,14)
assert w==('vertices',((6,7),(7,6)))
print('diamond',w)
