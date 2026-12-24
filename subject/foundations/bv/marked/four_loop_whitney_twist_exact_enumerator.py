from itertools import combinations,permutations
V=range(6)
P=list(combinations(V,2)); idx={e:i for i,e in enumerate(P)}
pm=list(permutations(V))
pmaps=[[idx[tuple(sorted((p[a],p[b])))] for a,b in P] for p in pm]
def mask(es): return sum(1<<i for i in es)
def canon(es):return min(mask(m[i] for i in es) for m in pmaps)
def connected(E):
 r={0}
 for _ in V:
  for i in E:
   a,b=P[i]
   if a in r or b in r:r.update((a,b))
 return len(r)==6
def fmt(E):return ' '.join(str(P[i][0])+str(P[i][1]) for i in E)
reps={}
for E in combinations(range(15),9):
 if connected(E):
  C=canon(E)
  if C not in reps:reps[C]=E
links=set();detail={}
for C,E in reps.items():
 for subset in range(1,1<<8):
  B=[i for j,i in enumerate(E) if (subset>>j)&1];A=[i for j,i in enumerate(E) if not((subset>>j)&1)]
  shared=set(v for i in A for v in P[i])&set(v for i in B for v in P[i])
  if len(shared)!=2:continue
  u,v=sorted(shared)
  def flip(w):return v if w==u else u if w==v else w
  F=A+[idx[tuple(sorted(map(flip,P[i])))] for i in B]
  D=canon(F)
  if D!=C:
   links.add(tuple(sorted((C,D))))
   detail[(C,D)]=(u,v,B,F)
print('count',len(reps),'links',len(links))
for C,D in sorted(links):
 print(fmt(reps[C]),'<->',fmt(reps[D]))
