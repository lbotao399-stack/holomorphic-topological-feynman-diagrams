"""Exact signed cofactors for four-terminal bipartite degree-four leaf extensions."""
from fractions import Fraction as F
from itertools import combinations,product
def inverse(A):
 n=len(A); M=[[F(x) for x in row]+[F(i==j) for j in range(n)] for i,row in enumerate(A)]
 for i in range(n):
  j=next(j for j in range(i,n) if M[j][i]); M[i],M[j]=M[j],M[i]
  v=M[i][i]; M[i]=[a/v for a in M[i]]
  for j in range(n):
   if j!=i and M[j][i]:
    v=M[j][i]; M[j]=[a-v*b for a,b in zip(M[j],M[i])]
 return [r[n:] for r in M]
def det(M):
 M=[list(r) for r in M]; d=1; n=len(M)
 for i in range(n):
  j=next((j for j in range(i,n) if M[j][i]),None)
  if j is None: return 0
  if i!=j: M[i],M[j]=M[j],M[i]; d=-d
  a=M[i][i]; d*=a
  for j in range(i+1,n):
   b=M[j][i]/a
   if b: M[j][i:]=[y-b*x for x,y in zip(M[i][i:],M[j][i:])]
 return d
def order_sign(seq): return (-1)**sum(x>y for i,x in enumerate(seq) for y in seq[i+1:])

base=[(p,j) for p in range(4) for j in range(4,7)]
bt=[0,1,2,3,6,9]
def table(extras):
 E=base+[(p,j) for j,fg in enumerate(extras,7) for p in (*fg,*[p for p in range(4) if p not in fg])]
 tree=bt+[12+4*i for i in range(len(extras))]
 n=len(E)-len(tree); V=range(1,7+len(extras)); S=[0]+[12+4*i+k for i in range(len(extras)) for k in (0,1)]
 A=[[int(v==b)-int(v==a) for a,b in E] for v in V]
 B=inverse([[r[i] for i in tree] for r in A])
 C=[]
 for i in range(len(E)):
  if i in tree: continue
  x=[F(j==i) for j in range(len(E))]
  for j,v in zip(tree,B): x[j]=-sum(a*r[i] for a,r in zip(v,A))
  C.append(x)
 ords=[i for i in range(len(E)) if i!=S[0]]
 idx={e:len(S)+i for i,e in enumerate(ords)}
 def block(top):
  hol=[e for e in ords if e not in top]
  a=det([[r[e] for e in top] for r in C])
  if not a:return 0
  b=det([[r[e] for e in S+hol] for r in C])
  return order_sign([idx[e] for e in top]+list(range(len(S)))+[idx[e] for e in hol])*a*b
 return block
seed=table(())
ss=[(t,seed(t)) for t in combinations(range(1,12),6)]
ss=[(t,int(s)) for t,s in ss if s]
assert len(ss)==108
for E in [((0,1),),((0,3),),((0,1),(2,3)),((0,3),(0,2)),((2,3),(1,2))]:
 src=table(E); n=0
 for t,s in ss:
  for w in product((2,3),repeat=len(E)):
   full=(*t,*(j for i,k in enumerate(w) for j in (12+4*i,13+4*i,12+4*i+k)))
   assert src(full)==s*(-1)**sum((i+1+(k==3)) for i,k in enumerate(w)), (E,t,w,src(full),s)
   n+=1
 print(E,n,flush=True)
