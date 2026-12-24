from collections import Counter
from itertools import combinations
E=[(0,1),(0,2),(0,3),(0,4),(0,5),(1,2),(2,3),(3,4),(4,5),(5,6),(6,1)]
A=2
tight=[]
for k in range(2,7):
 for V in combinations(range(7),k):
  S=tuple(i for i,(a,b) in enumerate(E) if a in V and b in V)
  if len(S)==2*k-3 and (k-2)%2==0:tight.append((V,S))
support=[s[0] for V,s in tight if A not in s and len(s)==1]
assert support==[0,1,3,4,5,10,6,7,8,9]
assert all(A in s for V,s in tight if len(s)>1)
def remove_contract(j):
 a,b=E[j]
 return [(tuple(sorted((a if u==b else u,a if v==b else v))),int(i==A)) for i,(u,v) in enumerate(E) if i!=j]
def series_parallel(F):
 out=[]
 while len(F)>1:
  c=Counter(e for e,r in F)
  pd=next((e for e,k in c.items() if k>1),None)
  if pd:
   ix=[j for j,(e,r) in enumerate(F) if e==pd][:2]
   a,b=[F[j][1] for j in ix]
   F=[p for j,p in enumerate(F) if j not in ix]+[(pd,a^b^1)]
   out.append(int(a==b==0))
   continue
  deg=Counter(v for e,r in F for v in e)
  j=next((u for u,k in deg.items() if k==2),None)
  if j is None:break
  G=[(p,r) for p,r in F if j in p]
  ep=tuple(sorted({v for p,r in G for v in p}-{j}))
  a,b=[r for p,r in G]
  F=[(p,r) for p,r in F if j not in p]+[(ep,a^b)]
  out.append(int(a==b==1))
 return F,sum(out)
seen={}
for j in sorted(support):
 F,power=series_parallel(remove_contract(j))
 hs=[e for e,r in F if r]
 seen[j]=(len(F),power,len(hs))
 if len(F)==8 and hs:
  assert len(hs)==2
  hub=next(iter(set(hs[0])&set(hs[1])))
  rims=tuple(next(v for v in e if v!=hub) for e in hs)
  assert tuple(sorted(rims)) in [e for e,r in F]
 if len(F)==10:
  assert len(hs)==1
 print(j,E[j],len(F),power,hs)
assert seen=={0:(1,2,0),1:(1,2,0),3:(1,2,0),4:(1,2,0),5:(8,1,2),6:(8,0,0),7:(8,0,0),8:(8,1,2),9:(10,0,1),10:(10,0,1)}
print('all ten actual facet supports and scalar topology classifications checked')

