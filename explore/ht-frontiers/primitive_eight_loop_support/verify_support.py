import json, sys
with open(sys.argv[1], encoding='utf-8') as source:
    NONBIP=json.load(source)
assert len(NONBIP)==35
from htk.graph import Graph
from itertools import combinations
from functools import lru_cache
from math import prod
p=1000003
def inv(M):
 n=len(M);A=[[x%p for x in row]+[int(i==j) for j in range(n)] for i,row in enumerate(M)]
 D=1
 for j in range(n):
  k=next(i for i in range(j,n) if A[i][j])
  if k!=j:A[k],A[j]=A[j],A[k];D=-D
  v=A[j][j];D=D*v%p;A[j]=[x*pow(v,-1,p)%p for x in A[j]]
  for i in range(n):
   if i!=j and A[i][j]:
    w=A[i][j];A[i]=[(x-w*y)%p for x,y in zip(A[i],A[j])]
 return [r[n:] for r in A],D%p
def determinant(M):
 A=[[x%p for x in row] for row in M];n=len(A);D=1
 for j in range(n):
  k=next((i for i in range(j,n) if A[i][j]),None)
  if k is None:return 0
  if k!=j:A[k],A[j]=A[j],A[k];D=-D
  v=A[j][j];D=D*v%p;w=pow(v,-1,p)
  for i in range(j+1,n):
   if A[i][j]:
    m=A[i][j]*w%p
    for l in range(j+1,n):A[i][l]=(A[i][l]-m*A[j][l])%p
 return D%p
def tr(A):return list(zip(*A))
def mul(A,B):return [[sum(x*y for x,y in zip(r,c))%p for c in tr(B)] for r in A]
def check(E,ts):
 g=Graph(10,E);B=g.incidence();C=g.cycle_matrix();n=len(C);N=len(E); dim=N-1; full=(1<<dim)-1
 assert g.tight(2) and n==8 and N==17 and ts[-1]==1
 Mi,U=inv(mul([[C[i][e]*ts[e] for e in range(N)] for i in range(n)],tr(C)))
 K=mul(mul(tr(C),Mi),C)
 W=[[B[e][i]*pow(ts[e],-1,p)%p for i in range(9)] for e in range(N)]
 Li,Ldet=inv(mul(tr(B),W));R=mul(W,Li)
 @lru_cache(None)
 def haf(S):
  if not S:return 1
  b=S&(-S);i=b.bit_length()-1;T=S^b
  return sum(K[i][j]*haf(T^(1<<j)) for j in range(dim) if T>>j&1)%p
 @lru_cache(None)
 def minor(S):
  return determinant([[row[i] for i in range(dim) if S>>i&1] for row in C])
 terms=[]
 for I in combinations(range(dim),n):
  top=sum(1<<i for i in I); a=minor(top)
  if not a:continue
  bot=full^top; b=minor(bot)
  if not b:continue
  J=tuple(i for i in range(dim) if bot>>i&1)
  sg=(-1)**sum(i>j for i in I for j in J)
  c=(sg*a*b*haf(top))%p
  if c:terms.append((c,J))
 def value(l):
  Y=[z[0] for z in mul(R,[[v] for v in l[:9]])]
  return pow(-2,-n//2,p)*sum(c*prod(Y[i] for i in J) for c,J in terms)%p
 zero=[];free=[];triples=[]
 for i,j in combinations(range(10),2):
  la=[0]*10;la[i]=1;la[j]=-1
  a=value(la)
  if (i,j) in E:assert a==0
  elif a:free.append((i,j,a))
  else:zero.append((i,j))
 for S in combinations(range(10),3):
  a=0
  for w in ([1,2,-3],):
   L=[0]*10
   for i,x in zip(S,w):L[i]=x
   a=value(L)
   if a:break
  if not a:triples.append(S)
 return U,Ldet,len(terms),len(free),zero,triples,free[:1]


from itertools import combinations
def bclasses():
 for cycles in ((),(4,),(6,),(8,),(4,4)):
  L=10-sum(cycles)
  for x in range(1,L//2+1):
   paths=(x,L-x)
   lists=[0,0]; missing=[]; desc=[]
   for n,cy,flip in [(n,1,0) for n in cycles]+[(paths[0],0,0),(paths[1],0,paths[0]%2)]:
    ids=[]
    for j in range(n):
     p=(j+flip)%2; ids.append(5*p+lists[p]);lists[p]+=1
    desc.append(ids)
    for k in range(n-1+cy):missing.append(tuple(sorted((ids[k],ids[(k+1)%n]))))
   assert lists==[5,5] and len(missing)==8
   missing=set(missing)
   E=[(i,j) for i in range(5) for j in range(5,10) if (i,j) not in missing]
   bad=[S for S in combinations(range(10),6) if sum(e[0] in S and e[1] in S for e in E)>=9]
   
   if not bad:yield cycles,paths,E

graphs=[("B",str((c,l)),E) for c,l,E in bclasses()]+[("N",str(i),E) for i,E in enumerate(NONBIP)]
for fam,k,E in graphs:
 E=[tuple(e) for e in E]
 res=check(E,list(range(1,17))+[1])
 print(fam,k,res,flush=True)
 assert res[3]==28 and not res[4] and not res[5],(fam,k,res)
assert len(graphs)==44
print("PASS",len(graphs))
