#!/usr/bin/env python3
"""Rank witness for a homogeneous obstruction to q19→q21 cross-pole equations."""
from itertools import combinations, permutations
P=65521
E=tuple(combinations(range(5),2))
rows=[[14,38,38,11,-101],[31,33,4,24,-92],[30,15,33,5,-83],[24,11,37,26,-98],[27,35,16,25,-103],[35,2,12,37,-86],[15,29,16,26,-86],[21,11,14,27,-73],[32,7,3,35,-77],[28,5,31,36,-100],[27,28,4,18,-77],[6,35,1,26,-68],[32,37,24,15,-108],[7,31,3,23,-64],[35,27,17,36,-115],[3,33,28,14,-78],[4,38,31,8,-81],[5,37,17,19,-78],[21,40,37,8,-106],[21,17,40,2,-80],[10,14,19,21,-64],[8,29,25,33,-95],[8,28,11,22,-69],[40,34,22,16,-112],[35,14,20,30,-99],[1,1,12,7,-21],[14,18,31,9,-72],[23,38,18,24,-103],[41,2,38,10,-91],[24,16,23,39,-102],[33,1,35,7,-76],[6,41,10,5,-62],[17,16,10,31,-74],[38,25,30,25,-118],[39,19,14,35,-107],[20,27,19,35,-101],[37,19,3,25,-84],[13,22,4,38,-77],[8,14,41,36,-99],[22,41,29,13,-105],[10,21,24,5,-60],[25,39,32,2,-98],[16,33,3,6,-58],[1,28,31,41,-101],[34,32,24,17,-107],[31,2,4,10,-47]]
labels=[[1,8,4,9,6,7,5,6,9,8],[10,6,2,2,6,3,10,9,6,9],[10,10,3,5,6,9,2,6,6,6],[4,4,4,8,9,10,5,6,4,9],[3,4,8,9,9,4,4,8,7,7],[2,5,9,8,6,7,9,3,5,9],[8,6,7,4,2,4,5,10,8,9],[9,4,7,10,5,6,1,9,5,7],[9,10,4,8,4,5,5,2,8,8],[6,3,2,9,10,5,7,7,6,8],[10,4,9,4,4,4,6,4,9,9],[3,8,10,7,5,5,6,8,5,6],[9,9,7,3,3,10,6,5,8,3],[5,10,7,5,4,4,8,9,7,4],[9,3,7,3,10,7,3,8,8,5],[10,3,5,9,5,3,7,8,5,8],[5,6,10,3,3,5,10,6,5,10],[3,2,10,7,6,10,10,8,5,2],[6,10,9,1,1,10,9,6,6,5],[8,5,10,2,10,3,10,6,5,4],[8,8,6,6,3,9,8,7,2,6],[2,7,2,10,2,10,10,9,5,6],[2,6,5,9,7,6,6,6,8,8],[10,6,9,1,1,10,9,8,7,2],[9,10,9,3,7,2,2,3,9,9],[9,10,5,4,2,2,8,8,7,8],[2,7,4,8,6,7,10,7,7,5],[6,7,9,6,2,9,8,5,5,6],[10,5,5,7,7,6,7,5,8,3],[9,6,2,6,9,3,9,9,5,5],[2,8,2,9,9,10,7,3,4,9],[4,6,4,7,8,8,10,9,3,4],[8,7,7,7,5,8,5,6,2,8],[1,6,8,7,10,2,8,7,8,6],[3,5,8,10,7,5,10,6,3,6],[9,5,1,6,9,6,5,10,3,9],[7,5,1,7,4,10,6,10,5,8],[6,5,8,9,9,9,5,6,5,1],[8,10,8,1,4,9,5,4,10,4],[7,1,8,8,6,1,5,10,7,10],[10,9,6,5,10,4,6,2,4,7],[7,7,7,9,1,5,10,6,5,6],[10,2,4,3,5,6,10,9,6,8],[10,4,8,5,3,8,6,10,5,4],[6,3,8,2,10,9,5,4,6,10],[4,7,10,10,2,10,6,7,3,4]]
assert len(rows)==len(labels)==46
assert all(P%d for d in range(2,256)) # P is prime
def stars(a):
 return tuple(sum(a[j] for j,e in enumerate(E) if i in e) for i in range(5))
def cuts(a):
 for mask in range(1,1023):
  par=list(range(5));h=0;w=0
  def find(a):
   while a!=par[a]:a=par[a]
   return a
  for j,(v,w0) in enumerate(E):
   if not (mask>>j)&1:continue
   x,y=find(v),find(w0)
   if x==y:h+=1
   else:par[x]=y
   w+=a[j]
  assert 2*w>21*h,(a,mask)
autos=tuple(permutations(range(5)))
allS=[stars(a) for a in labels]
assert len({tuple(sorted(s)) for s in allS})==46
for a,s in zip(labels,allS):
 assert min(a)>0 and sum(a)==63
 ss=sorted(s)
 assert 19<=ss[0]<=21<ss[1]
 cuts(a)
A=[]
for c in rows:
 assert sum(c)==0 and all(x%P for x in c)
 V=[[pow(x,-j,P) for j in range(32)] for x in c]
 A.append([sum(__import__("math").prod(V[ii][ss[j]] for j,ii in enumerate(t)) for t in autos)%P for ss in allS])
D=1
for j in range(46):
 k=next(k for k in range(j,46) if A[k][j])
 if k!=j:A[k],A[j]=A[j],A[k];D=-D
 d=A[j][j];D=D*d%P;m=pow(d,-1,P)
 for k in range(j+1,46):
  x=A[k][j]*m%P
  for l in range(j,46):A[k][l]=(A[k][l]-x*A[j][l])%P
print("LOW-H COTREE NULL SPACE MINOR",46,"det mod",P,D)

# Positive control: these same 46 explicit directions do not survive all strict same-pole rows.
rowspec=[[0,0,1],[0,1,0],[0,2,0],[0,2,1],[0,2,3],[0,3,0],[0,3,1],[0,3,2],[0,4,2],[0,4,3],[1,0,2],[1,0,3],[1,1,2],[1,1,3],[1,3,2],[2,0,3],[2,0,4],[2,1,3],[2,1,4],[3,0,2],[3,1,0],[3,2,0],[3,3,0],[4,0,1],[4,2,0],[4,2,1],[5,0,1],[5,0,2],[5,0,3],[5,2,0],[5,2,3],[5,3,0],[5,3,2],[6,0,1],[6,0,4],[6,1,0],[6,1,4],[6,2,0],[6,2,1],[6,2,4],[7,0,1],[8,0,4],[9,0,3],[14,0,3],[14,1,3],[42,0,2]]
edge={e:j for j,e in enumerate(E)}
def ei(a,b):return edge[tuple(sorted((a,b)))]
Vs=[[[pow(x,-j,P) for j in range(32)] for x in c] for c in rows]
def posrow(a,v,w):
 f=ei(v,w)
 B=[(ei(v,j),ei(w,j)) for j in range(5) if j not in (v,w)]
 Z=[(tuple(a),-63+4*a[f]+2*sum(a[r] for r,t in B))]
 for r,t in B:
  for u,sign in ((f,-1),(t,1)):
   b=list(a);b[r]-=1;b[u]+=1
   assert min(b)>0 and sum(b)==63
   cuts(b)
   Z.append((tuple(b),sign*(19-2*a[u])))
 return Z
M=[]
for idx,v,w in rowspec:
 Z=[(stars(a),k) for a,k in posrow(labels[idx],v,w)]
 M.append([sum(k*sum(__import__("math").prod(V[ii][ss[j]] for j,ii in enumerate(t)) for t in autos) for ss,k in Z)%P for V in Vs])
D=1
for j in range(46):
 k=next(k for k in range(j,46) if M[k][j])
 if k!=j:M[k],M[j]=M[j],M[k];D=-D
 d=M[j][j];D=D*d%P;m=pow(d,-1,P)
 for k in range(j+1,46):
  x=M[k][j]*m%P
  for l in range(j+1,46):M[k][l]=(M[k][l]-x*M[j][l])%P
print("SAME-POLE ROWS KILL DISPLAYED NULL SUBSPACE",46,"det mod",P,D)
