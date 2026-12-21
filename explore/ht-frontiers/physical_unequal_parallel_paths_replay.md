# Exact independent checker for unequal physical parallel paths

The proof and Dirichlet parameters are in physical_unequal_parallel_paths_all_marks.md. This replay checks rational oriented forms pointwise, using the canonical cycle basis from the pinned htk modules, direct differential-form Pfaffian, and raw Kirchhoff currents; the tested prediction uses only the source determinant and total path resistances. It also reorders each possible base path last, moves interior labels accordingly, and checks the pinned transport sign. It ran 14 fixtures (4 baseline plus base permutations), including loop four. Run with the pinned code directory in PYTHONPATH and PYTHONDONTWRITEBYTECODE=1.

```python
from htk.graph import Graph
from htk.linalg import *
from itertools import permutations
from random import Random
from math import factorial
def fixture(H,ll,srcs,tseed):
 m=len(ll)-1; D=H+1; N=sum(ll); nv=N-m+1
 edges=[]; paths=[]; pos=1; lamb=[[0]*H for j in range(nv-1)]
 for p,ell in enumerate(ll):
  vs=[0]+list(range(pos,pos+ell-1))+[nv-1]
  paths.append(list(range(len(edges),len(edges)+ell)))
  edges+=list(zip(vs,vs[1:]))
  for v,L in zip(vs[1:-1],srcs[p]): lamb[v]=L
  pos+=ell-1
 g=Graph(nv,edges)
 assert g.tight(D)
 B=g.incidence(); C=g.cycle_matrix()
 ts=[Fr(1+(j+tseed)%4,2) for j in range(N)]
 for j in paths[-1]:ts[j]=Fr(1,len(paths[-1]))
 W=[[B[e][j]/ts[e] for j in range(nv-1)] for e in range(N)]
 Y=matmul(W,solve(matmul(transpose(B),W),lamb))
 M=matmul([[C[r][e]*ts[e] for e in range(N)] for r in range(m)],transpose(C))
 Mi=inverse(M)
 q=lambda e:int(e in paths[-1])
 dM=[[[C[r][e]*C[s][e]-q(e)*C[r][-1]*C[s][-1] for s in range(m)] for r in range(m)] for e in range(N-1)]
 Pf=[[{} for s in range(m)] for r in range(m)]
 for a in range(N-1):
  for b in range(a+1,N-1):
   ab=matmul(matmul(dM[a],Mi),dM[b]);ba=matmul(matmul(dM[b],Mi),dM[a])
   mask=(1<<a)|(1<<b)
   for i in range(m):
    for j in range(i+1,m):Pf[i][j][mask]=-(ab[i][j]-ba[i][j])/2
 pf=pfaffian_forms(Pf)
 ps=[one_form([C[r][e]*Y[e][h]-q(e)*C[r][-1]*Y[-1][h] for e in range(N-1)]) for h in range(H) for r in range(m)]
 # Source determinant is independent of conductance.
 F=[[((p==r)-(p==m))*sum(-srcs[p][z][h] for z in range(j,len(srcs[p]))) for p in range(m+1) for j in range(ll[p]-1)] for h in range(H) for r in range(m)]
 S=det(F)
 E0=sum(i*(ll[i]-1) for i in range(m))
 gs=[1/sum(ts[e] for e in P) for P in paths[:-1]]
 mon=Fr((-1)**(H*E0)*S*factorial(m),2**m*factorial(m//2)) / (1+sum(gs))**(m//2)
 for x in gs:mon*=x
 assert wedge_all([pf]+ps).get((1<<(N-1))-1,0)==mon
 return (-1)**(H*E0)*S
rng=Random(9263)
for H,ll in [(2,(2,2,3)),(3,(2,3,4)),(3,(3,3,3)),(3,(3,3,3,4,4))]:
 # Avoid unnecessary exterior expansion while choosing a source with nonzero S.
 while True:
  X=[[[rng.randint(-2,2) for _ in range(H)] for _ in range(L-1)] for L in ll]
  m=len(ll)-1
  F=[[((p==r)-(p==m))*sum(-X[p][z][h] for z in range(j,len(X[p]))) for p in range(m+1) for j in range(ll[p]-1)] for h in range(H) for r in range(m)]
  if det(F):break
 a0=fixture(H,ll,X,0)
 for b in range(len(ll)):
  pm=tuple(i for i in range(len(ll)) if i!=b)+(b,)
  ell=tuple(ll[i] for i in pm)
  a=fixture(H,ell,[X[i] for i in pm],b+1)
  inversions=[(i,j) for i in range(len(pm)) for j in range(i+1,len(pm)) if pm[i]>pm[j]]
  ed=sum(ll[pm[i]]*ll[pm[j]] for i,j in inversions)
  ve=sum((ll[pm[i]]-1)*(ll[pm[j]]-1) for i,j in inversions)
  assert a==(-1)**((H+2)*ed+(H+1)*ve)*a0
 print(H,ll,X,a0)
```

Replay signed determinant outputs in listed fixture order: 18, 24, -12, 14400. These pointwise checks and transport comparisons do not rely on a fitted integrated value.
