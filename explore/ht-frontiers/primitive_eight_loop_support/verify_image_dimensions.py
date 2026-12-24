import json, sys
with open(sys.argv[1], encoding='utf-8') as source:
    NONBIP=json.load(source)
assert len(NONBIP)==35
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


from collections import Counter
from itertools import combinations
from math import comb
def autos(E):
 n=10; M=[[0]*n for _ in range(n)]
 for i,j in E:M[i][j]=M[j][i]=1
 color=[sum(r) for r in M]
 while True:
  keys=[(color[i],tuple(sorted(color[j] for j in range(n) if M[i][j]))) for i in range(n)]
  ix={k:a for a,k in enumerate(sorted(set(keys)))}
  D=[ix[k] for k in keys]
  if len(set(D))==len(set(color)):color=D;break
  color=D
 adj=[set(j for j in range(n) if M[i][j]) for i in range(n)]
 P={};out=[]
 def go():
  if len(P)==n: out.append(tuple(P[i] for i in range(n)));return
  ix=min((i for i in range(n) if i not in P),key=lambda i:(-len(adj[i]&P.keys()),color.count(color[i]),i))
  for j in range(n):
   if j not in P.values() and color[ix]==color[j] and all(M[ix][i]==M[j][k] for i,k in P.items()):
    P[ix]=j;go();del P[ix]
 go();return out
def invsign(P):
 return (-1)**sum(v>w for i,v in enumerate(P) for w in P[i+1:])
def cycles(P,S):
 used=set();out=[]
 for i in range(len(P)):
  if i in used:continue
  v=i;sg=1;k=0
  while v not in used:
   used.add(v);sg*=S[v];k+=1;v=P[v]
  out.append((k,sg))
 return tuple(out)
def coeff(C,N):
 a=[1]+[0]*N
 for k,s in C:
  for i in range(k,N+1):a[i]+=s*a[i-k]
 return a
def data(E,bip):
 E=list(map(tuple,E)); A=autos(E);N=17
 rows=[]
 for P in A:
  S=[(-1 if P[i]>P[j] else 1) for i,j in E]
  I=[E.index(tuple(sorted((P[i],P[j])))) for i,j in E]
  V=coeff(cycles(P,[1]*10),N)
  V=[v-(V[i-1] if i else 0) for i,v in enumerate(V)]
  rows.append((P,S,I,invsign(I),V,coeff(cycles(I,S),9),coeff(cycles(I,[1]*17),9)))
 seen=set();orbits=[]
 for e in range(17):
  if e not in seen:
   O={r[2][e] for r in rows};seen|=O;orbits.append(e)
 answer=[]
 for signed in ([True,False] if bip else [True]):
  M=[];U=[];D=[]
  for m in range(10):
   d=m+8
   character=lambda r:r[3]*(1 if signed else (r[1][0]**m))
   zz=sum(character(r)*r[4][d] for r in rows); ww=sum(r[5 if signed else 6][m] for r in rows)
   assert zz%len(rows)==ww%len(rows)==0
   good=[e for e in orbits if all(character(r)==r[1][e]**d for r in rows if r[2][e]==e)]
   M.append(ww//len(rows));U.append(zz//len(rows));D.append(len(good))
  answer.append((M,U,D))
 return len(A),answer
infos=[("B",str((c,l)),data(E,True)) for c,l,E in bclasses()]+[("N",str(i),data(E,False)) for i,E in enumerate(NONBIP)]
print("aut group counts",Counter(t[2][0] for t in infos))
for name,subset,which in [("signed all",infos,0),("ordinary bip",[x for x in infos if x[0]=="B"],1)]:
 print(name)
 for m in range(10):
  di=[x[2][1][which] for x in subset]
  rr=[u[1][m]-u[2][m] for u in di];M=[u[0][m] for u in di]
  print(m,min(M),max(M),min(rr),max(rr),sum(a<b for a,b in zip(M,rr)),min(u[2][m] for u in di),max(u[2][m] for u in di))
 print("low-degree first possible",Counter(next((m for m in range(10) if u[0][m]>=u[1][m]-u[2][m]),None) for u in di))
for line in infos:print("ROW",line)
