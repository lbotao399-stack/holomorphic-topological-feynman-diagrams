from itertools import permutations,product,combinations
E=list(combinations(range(5),2))
C=list(combinations(range(6),2))
orbits=set(); old=set(); seen=[]
def code(b,edges,n):
 return min(tuple(b[tuple(sorted((s[i],s[j])))] for i,j in edges) for s in permutations(range(n)))
for r in product(range(1,4),repeat=3):
 if sum(r)!=6:continue
 b={e:2 for e in E}
 for i,v in zip((1,2,3),r): b[0,i],b[i,4]=4-v,v
 a={e:5-b[e] for e in E}
 for m in range(1,1023):
  S=[e for j,e in enumerate(E) if m>>j&1];p=list(range(5))
  def f(v):
   while p[v]!=v:v=p[v]
   return v
  for i,j in S:p[f(i)]=f(j)
  assert sum(a[e] for e in S)-5*(len(S)-5+len(set(map(f,range(5)))))>0
 b.update({(i,5):2 for i in range(5)})
 assert all(5*(len(S)-1)>sum(b[e] for e in combinations(S,2))
            for k in (2,3,4) for S in combinations(range(6),k))
 orbits.add(code(b,C,6));old.add(code(a,E,5));seen.append(r)
assert len(seen)==7 and len(orbits)==len(old)==2
print('7 strict labeled rows, two distinct original and completed orbits')
