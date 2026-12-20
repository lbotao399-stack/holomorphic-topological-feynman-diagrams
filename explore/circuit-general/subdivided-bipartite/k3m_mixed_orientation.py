"""Standalone exact grouped K3,m split-colour orientation and source controls."""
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
base=[(p,j) for p in range(3) for j in range(3,7)]
bt=[0,1,2,3,4,8]
def tables(extras):
 E=base+[(p,j) for j,u in enumerate(extras,7) for p in (u,*[p for p in range(3) if p!=u])]
 tree=bt+[12+3*i for i in range(len(extras))]
 n=len(E)-len(tree); V=range(1,7+len(extras)); S=[0]+[12+3*i for i in range(len(extras))]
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
seed=tables(())
ss=[(t,seed(t)) for t in combinations(range(1,12),6)]
ss=[(t,int(s)) for t,s in ss if s]
assert len(ss)==108
for E in [(0,),(1,),(2,),(0,2),(1,2),(2,0,1)]:
 src=tables(E); n=0
 for t,s in ss:
  for w in product((1,2),repeat=len(E)):
   full=(*t,*(j for i,k in enumerate(w) for j in (12+3*i,12+3*i+k)))
   assert src(full)==s*(-1)**sum((i+2+(k==2)) for i,k in enumerate(w)), (E,t,w,src(full),s)
   n+=1
 print(E,n)

from functools import lru_cache
def raw(Eextra,seed,extra_source=False):
 E=base+[(p,j) for j,u in enumerate(Eextra,7) for p in (u,*[p for p in range(3) if p!=u])]
 nv=7+len(Eextra); tree=bt+[12+3*i for i in range(len(Eextra))]
 V=range(1,nv); n=len(E)-len(tree); S=[0]+[12+3*i for i in range(len(Eextra))]
 A=[[int(v==b)-int(v==a) for a,b in E] for v in V]
 B=inverse([[r[i] for i in tree] for r in A]); C=[]
 for i in range(len(E)):
  if i in tree:continue
  x=[F(j==i) for j in range(len(E))]
  for j,v in zip(tree,B):x[j]=-sum(a*r[i] for a,r in zip(v,A))
  C.append(x)
 @lru_cache(None)
 def minor(s):
  if len(set(s))<len(s):return 0
  rem=set(range(len(E)))-set(s); seen={0}
  for _ in V:
   old=len(seen)
   for e in rem:
    a,b=E[e]
    if a in seen or b in seen:seen|={a,b}
   if len(seen)==old:break
  if len(seen)<nv:return 0
  return int(det([[r[i] for i in s] for r in C]))
 def ground(edges,R,N):
  D=[[int(v==a)-int(v==b) for v in range(1,N)] for a,b in edges]
  G=[F(1,r) for r in R]
  L=inverse([[sum(g*d[i]*d[j] for g,d in zip(G,D)) for j in range(N-1)] for i in range(N-1)])
  gv=[[g*sum(r[i]*L[i][j] for i in range(N-1)) for j in range(N-1)] for r,g in zip(D,G)]
  cov=[[sum(gv[e][j]*D[f][j]*G[f] for j in range(N-1))/2 for f in range(len(edges))] for e in range(len(edges))]
  @lru_cache(None)
  def wick(s):
   return 1 if not s else sum(cov[s[0]][e]*wick(s[1:i]+s[i+1:]) for i,e in enumerate(s[1:],1))
  return gv,wick
 R=(F(1),)+tuple(F(seed*i+2,(i+seed)%4+1) for i in range(1,len(E))); X=[F(seed+i+1,seed+i+3) for i in range(len(S))]
 ordinary=[i for i in range(len(E)) if i!=0]; ns=[i for i in ordinary if i not in S]
 cp={e:len(S)+j for j,e in enumerate(ordinary)}; gv,w=ground(E,R,nv)
 out=F(0); marks=[E.index(e) for e in ((1,5),(2,6))]
 from math import prod
 for r0 in combinations(ns,n-len(S)+1):
  t=tuple(sorted((*r0,*S[1:]))); a=minor(t)
  if not a:continue
  h=tuple(i for i in ordinary if i not in t); b=minor((*S,*h))
  if not b:continue
  sg=order_sign([cp[i] for i in t]+list(range(len(S)))+[cp[i] for i in h])
  es=(*h,*marks)
  sample=extra_source
  if sample:
   assert len(Eextra)==1 and E[S[1]][0]!=0
   p=E[S[1]][0]
   shift=lambda e: X[1]*gv[e][E[S[1]][1]-1]+(1-X[1])*gv[e][p-1]
   weight=sum(shift(e)*prod(gv[e0][0] for j,e0 in enumerate(es) if j!=i) for i,e in enumerate(es))
  else:weight=prod(gv[e][0] for e in es)
  out+=sg*a*b*w(t)*weight
 E0=[e for j,k in enumerate(S) for e in ((E[k][0],nv+j),(nv+j,E[k][1]))]+[E[i] for i in ns]; 
 R0=[r for k,x in zip(S,X) for r in (R[k]*x,R[k]*(1-x))]+[R[i] for i in ns]
 lift=[k for k in S for _ in (0,1)]+ns
 gv,w=ground(E0,R0,nv+len(S)); marks0=[E0.index(E[e]) for e in marks]
 result=F(0)
 target=(n+1-len(S),1,2) if extra_source else (n+2-len(S),*([1]*len(S))); cols=(0,*range(nv-1,nv+len(S)-1))
 def coeff(es):
  p={(0,)*len(target):F(1)}
  for e in es:
   pp={}
   for u,v in p.items():
    for j,b in enumerate(u):
     if b<target[j]:
      v0=(*u[:j],b+1,*u[j+1:]);pp[v0]=pp.get(v0,0)+v*gv[e][cols[j]]
   p=pp
  return p.get(target,0)
 for ts in product(*(range(2*j,2*j+2) for j in range(1,len(S)))):
  for r0 in combinations([1,*range(2*len(S),len(E0))],n-len(S)+1):
   t=(*ts,*r0); a=minor(tuple(lift[e] for e in t))
   if not a:continue
   h=tuple(i for i in range(1,len(E0)) if i not in t); b=minor(tuple(lift[e] for e in h))
   if not b:continue
   result+=order_sign((*t,*h))*a*b*w(t)*coeff((*h,*marks0))
 s=len(S); sign=(-1)**(s*(s-1)//2+sum(e-i for i,e in enumerate(S)))
 assert out and result/R0[0]==sign*out,(Eextra,seed,result/R0[0]/out,sign)
 print('original chart and grouped virtual chart ratio',Eextra,seed,sign,'extra-source' if extra_source else 'minimal-source',flush=True)
for ex in [(1,),(2,),(1,2)]:
 for seed in (1,3):raw(ex,seed)

for ex in [(1,),(2,)]:
 for seed in (1,3):raw(ex,seed,True)
