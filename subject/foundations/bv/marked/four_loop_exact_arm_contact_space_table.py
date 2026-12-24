from itertools import combinations, permutations, combinations_with_replacement
from collections import Counter
import sympy as S
from sympy.polys.matrices import DomainMatrix

V=range(6)
pairs=list(combinations(V,2)); idx={p:i for i,p in enumerate(pairs)}
perms=list(permutations(V)); transforms=[[idx[tuple(sorted((p[i],p[j])))] for i,j in pairs] for p in perms]
mon=list(combinations_with_replacement(range(5),4)); mi={a:i for i,a in enumerate(mon)}
zero=(0,)*5
verts=[zero]+[tuple(int(i==j) for i in range(5)) for j in range(5)]
def sub(x,y): return tuple(a-b for a,b in zip(x,y))
def add(x,y): return tuple(a+b for a,b in zip(x,y))
def mul(x,k): return tuple(a*k for a in x)
def poly(ls):
 D={():1}
 for l in ls:
  E=Counter()
  for a,c in D.items():
   for i,v in enumerate(l):
    if v:E[tuple(sorted(a+(i,)))]+=c*v
  D={a:c for a,c in E.items() if c}
 return D
def vec(D): return [D.get(a,0) for a in mon]
def permrows(ls,sgn):
 for n,m in enumerate(mon):
  row=vec(poly([ls[i] for i in m]));row[n]-=sgn
  if any(row):yield row
def signature(a): return (-1)**sum(y<x for i,x in enumerate(a) for y in a[i+1:])
def connected(es,vs=V):
 z={next(iter(vs))}
 for _ in vs:
  for a,b in es:
   if a in z or b in z:z.update((a,b))
 return z==set(vs)
def generators(auts):
 identity=tuple(V); grp={identity}; gg=[]
 for p,s in auts:
  if p in grp:continue
  gg.append((p,s)); grp={identity}; work=[identity]
  for v in work:
   for g,_ in gg:
    x=tuple(g[i] for i in v)
    if x not in grp:grp.add(x);work.append(x)
 return gg

seen=set()
for ee in combinations(range(15),9):
 if ee in seen:continue
 es=[pairs[i] for i in ee]
 if not connected(es):continue
 auts=[]
 for p,mp in zip(perms,transforms):
  im=tuple(mp[i] for i in ee); key=tuple(sorted(im))
  seen.add(key)
  if key==ee:auts.append((p,signature(im)))
 rows=[]
 for p,s in generators(auts):
  rows.extend(permrows([sub(verts[p[i]],verts[p[0]]) for i in range(1,6)],s))
 def rank(rows):return DomainMatrix.from_Matrix(S.Matrix(rows)).rank() if rows else 0
 d0=70-rank(rows)
 arms={}
 for a in V:
  ns=[j if i==a else i for i,j in es if a in (i,j)]
  if len(ns)==2:
   u,v=ns; arms[a]=(u,v)
   t=verts.copy();t[a]=sub(add(verts[u],verts[v]),verts[a])
   rows.extend(permrows([sub(t[i],t[0]) for i in range(1,6)],-1))
 d1=70-rank(rows)
 for a,(u,v) in arms.items():
  arm=sub(mul(verts[a],2),add(verts[u],verts[v])); p=sub(verts[v],verts[u])
  b=next(i for i in V if i!=a)
  for j in V:
   if j in (a,b):continue
   q=sub(verts[j],verts[b]); r=vec(poly([arm,arm,arm,q]));s=vec(poly([arm,p,p,q]))
   rows.append([x-y for x,y in zip(r,s)])
 d2=70-rank(rows)
 bad=[]
 for k in (4,5):
  for vs in combinations(V,k):
   inside=[(a,b) for a,b in es if a in vs and b in vs]
   if len(inside)>=2*(k-1) and connected(inside,vs):bad.append(vs)
 print(' '.join(str(a)+str(b) for a,b in es),len(auts), len(arms),d0,d1,d2, '*' if bad else '')
