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


families=((0,2,3),(1,2,3),(0,2,3),(1,2,3))
E=((0,1),)+tuple((families[j][i],4+j) for i in range(3) for j in range(4))
E+=tuple((i,j) for j in (8,9) for i in range(4))
V=range(1,10)
S=(13,14,17,18)
def build():
 A=[[int(v==b)-int(v==a) for a,b in E] for v in V]
 tree=None
 for t in combinations(range(len(E)),9):
  if det([[F(r[i]) for i in t] for r in A]):
   tree=t;break
 assert tree is not None
 B=inverse([[r[i] for i in tree] for r in A])
 C=[]
 for i in range(len(E)):
  if i not in tree:
   x=[F(i==j) for j in range(len(E))]
   for j,v in zip(tree,B):x[j]=-sum(a*r[i] for a,r in zip(v,A))
   C.append(x)
 return E,S,len(C),None,C
from math import prod
from functools import lru_cache
def go(extras,prime,salt):
 E,S,n,block,C=build(); N=len(E); nv=10; s=len(S); V=list(range(1,nv))
 R=[F((i+1)*salt+2,(i+salt)%4+1) for i in range(N)];R[0]=F(1)
 f=[F(2*j+salt+1,2*j+salt+3) for j in range(s)]
 ns=tuple(i for i in range(N) if i not in S and i!=0)
 Em=(E[0],)+tuple(e for j,u in enumerate(S) for e in ((E[u][0],nv+j),(nv+j,E[u][1])))+tuple(E[i] for i in ns)
 Rm=(R[0],)+tuple(t for u,x in zip(S,f) for t in (R[u]*x,R[u]*(1-x)))+tuple(R[i] for i in ns)
 lift=(0,)+tuple(u for u in S for _ in (0,1))+ns
 xyz=[1]+[2*j+salt for j in range(s)]
 lam=[F(0)]*(nv+s);lam[1]=xyz[0]
 for j,y in enumerate(xyz[1:]):lam[nv+j]=y
 eff=lam[:nv]
 for j,u in enumerate(S):
  p,v=E[u];eff[p]+=(1-f[j])*lam[nv+j];eff[v]+=f[j]*lam[nv+j]
 def ring(a):
  a=F(a); return a.numerator*pow(a.denominator,-1,prime)%prime
 def calculate(edges,times,source):
  g=[ring(1/t) for t in times]
  D=[[int(v==a)-int(v==b) for v in range(1,len(source))] for a,b in edges]
  d=len(source)-1
  A=[[sum(w*r[i]*r[j] for w,r in zip(g,D))%prime for j in range(d)]+[int(i==j) for j in range(d)] for i in range(d)]
  for i in range(d):
   j=next(j for j in range(i,d) if A[j][i]); A[i],A[j]=A[j],A[i]
   w=pow(A[i][i],-1,prime); A[i]=[x*w%prime for x in A[i]]
   for j in range(d):
    if i!=j and A[j][i]:
     w=A[j][i];A[j]=[(x-w*y)%prime for x,y in zip(A[j],A[i])]
  dg=[[w*sum(x*A[i][d+j] for i,x in enumerate(r))%prime for j in range(d)] for w,r in zip(g,D)]
  curr=[sum(a*ring(x) for a,x in zip(r,source[1:]))%prime for r in dg]
  G=[[sum(a*x for a,x in zip(r,D[f]))*g[f]*pow(2,-1,prime)%prime for f in range(len(edges))] for r in dg]
  @lru_cache(maxsize=400000)
  def wick(t):
   return 1 if not t else sum(G[t[0]][e]*wick((*t[1:i],*t[i+1:])) for i,e in enumerate(t[1:],1))%prime
  return curr,wick
 u,wick=calculate(E,R,eff)
 um,wm=calculate(Em,Rm,lam)
 @lru_cache(None)
 def minor(c):
  rest=set(range(N))-set(c); seen={0}
  for _ in V:
   old=len(seen)
   for e in rest:
    u,v=E[e]
    if u in seen or v in seen:seen.update((u,v))
   if len(seen)==old:break
  return int(det([[row[e] for e in c] for row in C])) if len(seen)==nv else 0
 red=0; raw=0; count=0
 cp={u:s+j for j,u in enumerate(i for i in range(N) if i!=0)}
 ea=(2,4);eb=(2,5)
 for tail in combinations(ns,n-s):
  t=(*S,*tail)
  a=minor(t)
  if not a:continue
  h=tuple(i for i in ns if i not in t)
  hol=(*S,*h)
  b=minor(hol)
  if not b:continue
  if 0 not in t:
   sg=order_sign((*[cp[i] for i in t],*range(s),*[cp[i] for i in h]))
   red=(red+sg*a*b*wick(tuple(t))*prod(u[i] for i in (*h,E.index(ea),E.index(eb))))%prime
  for p in product(*(range(1+2*j,3+2*j) for j in range(s))):
   tt=(*p,*(1+2*s+ns.index(i) for i in tail))
   hh=tuple(i for i in range(1,len(Em)) if i not in tt)
   assert tuple(lift[i] for i in hh)==hol
   sg=order_sign((*tt,*hh))
   raw=(raw+sg*a*b*wm(tuple(tt))*prod(um[i] for i in (*hh,Em.index(ea),Em.index(eb))))%prime
   count+=1
 phase=1
 assert red and raw==phase*ring(Rm[0])*red*prod(xyz[1:])%prime,(extras,prime,raw,red)
 print(extras,prime,salt,count,raw,red,phase,flush=True)

for p,s in ((10007,1),(10009,3)):go('marked projected graph',p,s)
