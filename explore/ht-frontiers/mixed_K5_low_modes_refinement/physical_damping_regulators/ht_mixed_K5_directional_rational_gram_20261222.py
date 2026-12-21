from fractions import Fraction as F
from itertools import permutations
from functools import lru_cache
Z=(0,0,0)
def cn(v):return {Z:F(v)}
def add(*polys):
 r={}
 for p in polys:
  for k,v in p.items():r[k]=r.get(k,F(0))+v
 return {k:v for k,v in r.items() if v}
def scl(p,v):return {k:c*v for k,c in p.items()}
def mul(p,q):
 r={}
 for i,a in p.items():
  for j,b in q.items():
   k=tuple(i[t]+j[t] for t in range(3))
   r[k]=r.get(k,F(0))+a*b
 return {k:v for k,v in r.items() if v}
def sub(p,q):return add(p,scl(q,-1))
def sym(p):
 return scl(add(*[{tuple(k[i] for i in s):v for k,v in p.items()} for s in permutations(range(3))]),F(1,6))
P,Q,D=[add(cn(F(1,2)),{tuple(int(i==j) for i in range(3)):-F(1,2)}) for j in range(3)]
S=[sub(D,cn(F(1,3))),sub(mul(Q,Q),sym(mul(Q,Q)))]
f=mul(sub(cn(1),D),mul(D,D))
S+=[sub(f,sym(f))]
weight=mul(mul(P,Q),D)
@lru_cache(None)
def poch(t,n):
 return F(1) if n==0 else (t+n-1)*poch(t,n-1)
def raw(p):
 return sum(c*poch(F(1,2),i)*poch(F(1,2),j)*poch(F(1,2),k)/poch(F(3,2),i+j+k)
            for (i,j,k),c in p.items())
def E(p):return raw(mul(weight,p))/raw(weight)
assert E(mul(D,D))==F(7,55)
G=[[E(mul(x,y)) for y in S] for x in S]
A=[row+[F(i==j) for j in range(3)] for i,row in enumerate(G)]
for k in range(3):
 z=A[k][k];assert z>0
 A[k]=[x/z for x in A[k]]
 for i in range(3):
  if i!=k:
   z=A[i][k];A[i]=[x-z*y for x,y in zip(A[i],A[k])]
I=[row[3:] for row in A]
norm=lambda j:sum(abs(row[j]) for row in I)
B=F(11,48*31)*norm(0)+F(203,7150*127)*norm(2)
R=2
while B/R**5>=F(1,2):R+=1
u=[-F(11,48*31*R**5),F(0),F(203,7150*127*R**7)]
c=[sum(x*y for x,y in zip(row,u)) for row in I]
assert [sum(x*y for x,y in zip(row,c)) for row in G]==u
assert sum(map(abs,c))<F(1,2)
print('normalizer',raw(weight))
print('Gram',[[str(v) for v in row] for row in G])
print('B',B,'R',R)
print('coefficients',[str(v) for v in c])
