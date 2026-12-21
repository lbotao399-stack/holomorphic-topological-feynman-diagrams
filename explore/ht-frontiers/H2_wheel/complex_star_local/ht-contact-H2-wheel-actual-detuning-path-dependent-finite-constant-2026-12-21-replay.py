import sympy as S
from itertools import permutations, combinations_with_replacement, product
from collections import defaultdict
N=4; Bv=S.symbols('B0:8'); U=S.symbols('U0:4')
bare=[(1,2),(2,3),(3,4)]
short=[(0,1),(0,2),(0,3),(0,4),(1,4)]
edges=bare+short
def inc(e):
 i,j=e;return S.Matrix([int(k==j)-int(k==i) for k in range(1,5)])
B=[inc(e) for e in edges]
S0=sum((v*v.T for v in B),S.zeros(4))
T0=S0.det();C0=S0.inv()
p=B[0];q=B[2]
AA=(p.T*C0*p)[0];BB=(q.T*C0*q)[0];DD=(p.T*C0*q)[0]
print('tree',T0,'cov',AA,BB,DD,'gamma',DD**2/(AA*BB),flush=True)
def wedge(a,b):
 out=defaultdict(lambda:S.Integer(0))
 for I,x in a.items():
  for J,y in b.items():
   if set(I)&set(J):continue
   sg=(-1)**sum(i>j for i in I for j in J)
   out[tuple(sorted(I+J))]+=sg*x*y
 return {I:c for I,c in out.items() if c}
def prim(v,h):
 p=[(v.T*S.Matrix(Bv[i::2]))[0] for i in range(2)]+[(v.T*S.Matrix(U))[0]/2]
 forms=[{(3*i+j,):v[i] for i in range(4) if v[i] and 3*i+j!=11} for j in range(3)]
 if h is None:
  out=defaultdict(lambda:S.Integer(0))
  for j in range(3):
   k,l=[a for a in range(3) if a!=j]
   for I,c in wedge(forms[k],forms[l]).items():out[I]+=(-1)**j*p[j]*c
  return out
 if h==0:
  return {**{I:-p[1]*x for I,x in forms[2].items()},**{I:p[2]*x for I,x in forms[1].items()}}
 return {**{I:p[0]*x for I,x in forms[2].items()},**{I:-p[2]*x for I,x in forms[0].items()}}
def cofactor(COL):
 F={():S.Integer(1)}
 for b0,h in zip(B,[None]*3+list(COL)):
  F=wedge(F,prim(b0,h))
 return S.Poly(S.cancel(-2*F.get(tuple(range(11)),0)/U[-1]),*Bv,*U)
def contraction(L,C):
 if not L:return S.Integer(1)
 return sum(S.prod(C[a,b] for a,b in zip(L,p0)) for p0 in permutations(range(4),len(L))) if False else None
from functools import lru_cache
@lru_cache(None)
def small(E,L):
 if not E:return S.Integer(1)
 a=E[0]
 return sum(C0[a,b]*small(E[1:],L[:j]+L[j+1:]) for j,b in enumerate(L))

COL=(0,0,0,1,0);P=cofactor(COL)





from sympy.polys.rings import ring
from sympy.polys.domains import ZZ
from collections import Counter
from itertools import product
from math import factorial
R,*V=ring('p,r,q,a,b,c,d,e',ZZ)
N=4
MM=[[sum((int(v[i])*int(v[j])*l for v,l in zip(B,V)),R.zero) for j in range(N)] for i in range(N)]
def Dp(M):
 from itertools import permutations
 acc=R.zero
 for z in permutations(range(len(M))):
  a=R.one
  for i,j in enumerate(z):a*=M[i][j]
  acc+=a*(-1)**sum(z[i]>z[j] for i in range(len(z)) for j in range(i+1,len(z)))
 return acc
tree=Dp(MM)
adj=[[(-1)**(i+j)*Dp([[MM[l][k] for k in range(N) if k!=i] for l in range(N) if l!=j]) for j in range(N)] for i in range(N)]
def mul(A):
 d=R.one
 for a in A:d*=a
 return d
def wick(F,G):
 pq=sum((int(F[i])*int(G[j])*adj[i][j] for i in range(N) for j in range(N) if F[i] and G[j]),R.zero)
 qa=[adj[i][0] for i in range(N)]+[sum((int(G[i])*adj[i][0] for i in range(N) if G[i]),R.zero)]
 pa=[sum((int(F[j])*adj[i][j] for j in range(N) if F[j]),R.zero) for i in range(N)]+[pq]
 acc=R.zero 
 for ex,c0 in P.terms():
  if any(ex[i] for i in (0,2,4,6)):continue
  aa=[i//2 for i in range(1,8,2) for _ in range(ex[i])]+[4]
  u=[i for i in range(4) for _ in range(ex[8+i])]
  Top=sum((adj[u[0]][u[i]]*adj[u[j]][u[k]] for i,j,k in [(1,2,3),(2,1,3),(3,1,2)]),R.zero)
  Hol=sum((mul([pa[a]]+[qa[b] for j,b in enumerate(aa) if j!=i]) for i,a in enumerate(aa)),R.zero)
  c=48*c0;assert c.is_Integer
  acc+=int(c)*Top*Hol
 return acc*pq
K=wick(p,q)-wick(q,p)
reflect=lambda key:(key[2],key[1],key[0],key[6],key[5],key[4],key[3],key[7])
N=K+R.from_dict({reflect(key):v for key,v in K.items()})
assert all(sum(key)==21 for key in N)
assert all(key[1]<=6 for key in N)
print("N=32*raw, tree and numerator",len(tree),len(N),"max",max(abs(v) for v in N.values()),flush=True)
print("abs L1",sum(abs(v) for v in N.values()),flush=True)
def index(key):
 z=[0]*256
 for k in range(1,256):
  j=k&(-k);z[k]=z[k-j]+key[j.bit_length()-1]
 return z
Tmax=[0]*256
for k in tree:
 z=index(k)
 for i,value in enumerate(z):
  if value>Tmax[i]:Tmax[i]=value
w=[7,5,7,3,3,3,3,3]
ww=index(w)
# A support-only dynamic programming audit.
Mmax=[0]*256
for k in N:
 z=index(k)
 for i,val in enumerate(z):
  if val>Mmax[i]:Mmax[i]=val
twice=[19*Tmax[i]-ww[i]-2*Mmax[i] for i in range(1,255)]
print("2beta margin histogram",sorted(Counter(twice).items()),flush=True)
print("worst",[(list(j for j in range(8) if i&(1<<j)),19*Tmax[i]-ww[i]-2*Mmax[i]) for i in range(1,255) if 19*Tmax[i]-ww[i]-2*Mmax[i]<=0],flush=True)
print("minimum witnesses",[(i,Tmax[i],Mmax[i],ww[i]) for i in range(1,255) if 19*Tmax[i]-ww[i]-2*Mmax[i]==min(twice)],flush=True)

assert len(tree)==45 and all(v==1 and sum(k)==4 for k,v in tree.items())
assert len(N)==98592 and sum(abs(v) for v in N.values())==311521836 and sum(N.values())==-301149900
assert N==R.from_dict({reflect(k):v for k,v in N.items()})
assert min(twice)==2 and Counter(twice)[2]==5
assert sorted(Counter(twice).items())==[(2,5),(3,9),(4,7),(5,5),(6,20),(7,9),(8,16),(9,8),(10,32),(11,15),(12,14),(13,22),(14,18),(15,11),(16,14),(17,9),(18,19),(19,1),(20,13),(22,6),(24,1)]
def hepp(order):
 masks=[];s=0
 for j in order[:-1]:
  s|=1<<j;masks.append(s)
 def low(k):
  pref=0;total=sum(k)
  for j in order[:-1]:
   pref+=k[j];yield total-pref
 D={tuple(2*(q-(4-Tmax[S])) for q,S in zip(low(k),masks)):v for k,v in tree.items()}
 A={tuple(ww[255-S]+2*q-19*(4-Tmax[S])-1 for q,S in zip(low(k),masks)):v for k,v in N.items()}
 assert all(all(j>=0 for j in k) for k in D)
 assert all(all(j>=1 for j in k) for k in A)
 assert D[(0,)*7]==1 and len(D)==45 and len(A)==98592
 return A,D

from fractions import Fraction as Q
from math import lcm
from itertools import product
L0=lcm(*range(1,77))
mass=lambda e,v: v*__import__('math').prod(L0//(k+1) for k in e)
def greedy(A):
 ds=sorted(((e,mass(e,-v)) for e,v in A.items() if v<0),key=lambda kv:(sum(kv[0]),kv[0]))
 ps=sorted(((e,mass(e,v)) for e,v in A.items() if v>0),key=lambda kv:(sum(kv[0]),kv[0]))
 n=len(ds); masks=[]
 for j in range(7):
  bins=[bytearray((n+7)//8) for _ in range(76)]
  for i,(e,z) in enumerate(ds):bins[e[j]][i//8]|=1<<(i%8)
  out=[];b=0
  for r in bins:
   b|=int.from_bytes(r,'little');out.append(b)
  masks.append(out)
 active=(1<<n)-1
 cap=[c for d,c in ds]
 fail=0;tot=0; leftover=[];badzero=0
 for e,v in ps:
  tot+=v;b=active
  for j,k in enumerate(e):b&=masks[j][k]
  if not b:badzero+=1
  while b and v:
   i=b.bit_length()-1
   d=min(v,cap[i]);v-=d;cap[i]-=d
   if not cap[i]:
    bit=1<<i;active^=bit;b^=bit
  if v:fail+=v;leftover.append((e,v))
 return fail,tot,cap,leftover,badzero

def partial(pref,low=None):
 if low is None:low=[i for i in range(8) if i not in pref]
 cuts=[];m0=0
 for j in pref[:-1]:m0|=1<<j;cuts.append(m0)
 def project(k):
  total=sum(k);v=0
  out=[]
  for i in pref[:-1]:v+=k[i];out.append(total-v)
  return out+[k[i] for i in low]
 A={}
 D={}
 for k,v in N.items():
  z=project(k)
  ex=tuple(ww[255-j]+2*z[i]-19*(4-Tmax[j])-1 for i,j in enumerate(cuts))+tuple(w[j]+2*z[len(cuts)+i]-1 for i,j in enumerate(low))
  A[ex]=v
 for k,v in tree.items():
  z=project(k)
  ex=tuple(2*(z[i]-(4-Tmax[j])) for i,j in enumerate(cuts))+tuple(2*z[len(cuts)+i] for i,j in enumerate(low))
  D[ex]=v
 assert len(A)==len(N) and len(D)==len(tree)
 assert min(min(e) for e in A)>=1 and min(min(e) for e in D)>=0
 return A,D

from itertools import permutations
from collections import Counter
rot=[]
for shift in range(4):
 for flip in [1,-1]:
  vv={0:0,**{i:1+(shift+flip*(i-1))%4 for i in range(1,5)}}
  labels=tuple(edges.index(tuple(sorted([vv[a],vv[b]]))) for a,b in edges)
  rot.append(labels)
assert len(set(rot))==8
def orbit(pref):
 base0=sorted(i for i in range(8) if i not in pref)
 A0,D0=partial(pref,base0); R={}
 images=set()
 for g in rot:
  pp=tuple(g[i] for i in pref)
  if pp in images:continue
  images.add(pp)
  low=[g[i] for i in base0]
  A,D=partial(pp,low)
  assert D==D0
  for e,c in A.items():R[e]=R.get(e,0)+c
 return {e:c for e,c in R.items() if c},D0,images

Sym=R.zero
for g in rot:
 Sym+=R.from_dict({tuple(k[g.index(i)] for i in range(8)):v for k,v in (V[0]**2*V[1]*V[2]**2*N).items()})
print('SYM',len(Sym),flush=True)
from heapq import heappop,heappush,heapify
def divfast(F,D):
 d=dict(F);k0=max(D);div=[(tuple(a-b for a,b in zip(k,k0)),v) for k,v in D.items() if k!=k0];assert D[k0]==1
 h=[tuple(-x for x in k) for k in d];heapify(h);q={}
 while h:
  a=tuple(-x for x in heappop(h));c=d.pop(a,0)
  if not c:continue
  j=tuple(v-w for v,w in zip(a,k0))
  if min(j)<0:return q,(a,c)
  q[j]=c
  for delta,t in div:
   b=tuple(x+y for x,y in zip(a,delta));o=d.get(b,0)
   d[b]=o-c*t
   if not o:heappush(h,tuple(-x for x in b))
 return q,None
Gsym=Sym
Sym=N
for j in range(2):
 Q0,err=divfast(Sym,tree)
 assert err is None,err
 Sym=Q0
 print('EXACT FAST DIV',j,len(Sym),sum(abs(v) for v in Sym.values()),flush=True)

J=R.from_dict(Sym)
assert len(J)==5590 and sum(abs(v) for v in J.values())==170688
assert all(sum(k)==13 for k in J) and J*tree**2==N
assert J==R.from_dict({reflect(e):v for e,v in J.items()})
idx=[0]*256
for e in J:
 z=index(e)
 for m,v in enumerate(z):idx[m]=max(idx[m],v)
assert min(15*Tmax[m]-ww[m]-2*idx[m] for m in range(1,255))>=2
Sym=R.zero
for g in rot:
 Sym+=R.from_dict({tuple(k[g.index(i)] for i in range(8)):v for k,v in (V[0]**2*V[1]*V[2]**2*J).items()})
Qsym=R.from_dict(Sym)
assert len(Gsym)==232112 and len(Qsym)==16810 and sum(abs(c) for c in Qsym.values())==1290912
assert Qsym*tree**2==Gsym
assert all(sum(k)==18 for k in Qsym)
assert all(Qsym==R.from_dict({tuple(k[g.index(i)] for i in range(8)):v for k,v in Qsym.items()}) for g in rot)
# Establish exact power, independently of the division strategy: at the simple root p=-7/8 of specialized Δ=21+24p, the degree-18 quotient is not zero.
H=sum(v*S.Rational(-7,8)**k[0] for k,v in Qsym.items())
assert H==S.Rational(260819433,36864)
from fractions import Fraction as F
from math import comb,factorial
from functools import lru_cache
@lru_cache(None)
def I(j):
 # Exact coefficients in (1/sqrt(3), pi), integral from 0 to 1/sqrt(3).
 if j==1:return F(0),F(1,6)
 if j<=0:return sum(F(comb(-j,h),3**h*(2*h+1)) for h in range(-j+1)),F(0)
 a,b=I(j-1);c=F(2*j-3,2*j-2)
 return F(1,2*j-2)*F(3,4)**(j-1)+c*a,c*b
def ratmono(q,j):
 a=b=F(0)
 for h in range(q+1):
  v=comb(q,h)*(-1)**(q-h);aa,bb=I(j-h);a+=v*aa;b+=v*bb
 return a,b
def pairmon(k,l):
 m=k+1;n=l+1; j=7-m
 for h in range(6-n+1):
  c=2**(2*n+2)*(-3)**h*comb(6-n,h)
  aa,bb=ratmono(n+h,j)
  yield c*aa,c*bb
def coeff(Num,i,j):
 out=defaultdict(int)
 for e,v in Num.items():out[e[i],e[j]]+=v
 A=B=F(0)
 for (k,l),c in out.items():
  # B(1.5+k,6-k); integer factorial and exact half-factor recurrence.
  beta=F(2,3)
  for h in range(1,6-k):beta*=F(h,F(3,2)+k+h)
  # Correct base B(1.5+k,1).
  beta*=F(3,2)/(F(3,2)+k)
  for a,b in pairmon(k,l): A+=c*beta*a; B+=c*beta*b
 return A,B
from itertools import product
from math import lcm
@lru_cache(None)
def Cterm(k,l):
 alpha=F(3,2)+k; bb=1/alpha
 for h in range(1,6-k):bb*=h/(alpha+h)
 bet=bb*F(3,2)**(k+l)
 xx=list(pairmon(k,l))
 return tuple(bet*sum(w[i] for w in xx) for i in range(2))

from math import comb,prod,isqrt
from itertools import combinations
import os

from sympy.polys.rings import ring
from sympy.polys.domains import ZZ
from collections import defaultdict,Counter
rr,u1,u2,u3,v1,v2,v3=ring('u1,u2,u3,v1,v2,v3',ZZ)
U=u1*u2+u1*u3+u2*u3;V=v1*v2+v1*v3+v2*v3
G=defaultdict(dict)
for e,c in Qsym.items():
 M,N=(e[1],e[0],e[4]),(e[2],e[7],e[6])
 k,l=e[3],e[5];m,n=sum(M),sum(N)
 assert m+n+k+l==18 and m>=4 and n>=4
 y=tuple(5-j for j in (*M,*N))
 q=G[k,l,m,n];q[y]=q.get(y,0)+c
G={k:rr.from_dict({p:c for p,c in v.items() if c}) for k,v in G.items()}
groups=sorted({(k,l) for k,l,m,n in G})
zero=rr.zero
get=lambda k,l,m,n:G.get((k,l,m,n),zero)
def safe(P,L):
 Q,rem=divmod(P,L)
 assert not rem and Q*L==P
 return Q

Rows=defaultdict(int)
for (k,l,m,n),P in G.items():
 d=0
 if m==4:P=safe(P,U)
 if n==4:P=safe(P,V)
 for e,c in P.items():Rows[(*e,max(m-5,0),max(n-5,0),k,l)]+=c
UE={i:list((U**i).items()) for i in range(10)};VE={i:list((V**i).items()) for i in range(10)}
@lru_cache(None)
def ipow(j):
 if j==1:return (),F(1)
 if j<=0:return tuple((F(comb(-j,h),2*h+1),-h,0) for h in range(-j+1)),F(0)
 a,b=ipow(j-1);r=j-1
 return ((F(1,2*r),r,-r),*((F(2*j-3,2*j-2)*x,i,m) for x,i,m in a)),F(2*j-3,2*j-2)*b
@lru_cache(None)
def ch(k,l,A,B):
 T=A+B+A*B;BB=1+B;CC=1+A
 al=F(3,2)+k;be=1/al
 for h in range(1,6-k):be*=h/(al+h)
 M,N=k+1,l+1
 a=b=F()
 for h in range(7-N):
  z0=2*be*comb(6-N,h)*(-1)**h
  for j in range(N+h+1):
   u,v=ipow(7-M-j);c=z0*comb(N+h,j)*(-1)**(N+h-j);q=k+l+h
   for x,i,m in u:a+=c*x*T**(q+i)*BB**(l-k+5+m)*CC**(5+m)
   if v:b+=c*v*T**q*BB**(l-k+5)*CC**5
 return a,b

def quadratic():
 from sympy.polys.rings import ring
 from sympy.polys.domains import QQ_I
 from math import factorial
 from fractions import Fraction as F
 from collections import Counter
 RR,a=ring('a',__import__('sympy').QQ); C=1+a
 rec=[]
 stat=Counter()
 for (i,j,k,l,m,n,p,q,r,s),c in Rows.items():
  if r+s not in (6,7) or not c:continue
  stat[r+s,p,q]+=1
  if p+q!=2:continue
  rec.append((p,q,r,s,i+l,j+m,c))
 D=max((v-r+s for p,q,r,s,u,v,c in rec),default=0)
 out=defaultdict(lambda:RR.zero)
 for p,q,r,s,u,v,c in rec:
  z=RR.domain(F(64 if r+s==6 else 96,135135))*c*factorial(5-r)*factorial(5-s)*(-1)**v*a**(u+v)*C**(D-v+r-s)
  out[r+s,p,q]+=z
 print('quadratic physical normal jet inventory',sorted(stat.items()),'clearance C degree',D,flush=True)
 def at_i(P):
  return sum(QQ_I(0,1)**e[0]*F(int(c.numerator),int(c.denominator)) for e,c in P.items())/QQ_I(1,1)**D
 for k,P in sorted(out.items()):print(k,'cleared',P,'at i',at_i(P),flush=True)
 
 assert len(out)==4 and all(not x for x in out.values())
 assert stat[(7,0,1)]==stat[(7,1,0)]==0
 print("first two singular weighted source orders excluded exactly")

quadratic()
def cubic_and_regular():
 from math import factorial
 from fractions import Fraction as F
 from collections import defaultdict,Counter
 from functools import lru_cache
 from sympy.polys.rings import ring
 from sympy.polys.domains import QQ,QQ_I
 R,a=ring('a',QQ);C=1+a
 assert len(Rows)>10000
 @lru_cache(None)
 def gh(n):
  if n==0:return F(1)
  if n>0:return (F(n)-F(1,2))*gh(n-1)
  return gh(n+1)/(F(n)+F(1,2))
 rec=[]
 for (i,j,k,l,m,n,p,q,r,s),c in Rows.items():
  if p+q+r+s==8 or (r+s in (5,6,7) and p+q in (2,3)):
   rec.append((i,j,k,l,m,n,p,q,r,s,c))
 D=max(j+m-r+s for i,j,k,l,m,n,p,q,r,s,c in rec)
 @lru_cache(None)
 def shp(i,j,r,s):
  return (-1)**j*a**(i+j)*C**(D-j+r-s)
 dct=defaultdict(lambda:R.zero);reg=defaultdict(lambda:R.zero)
 for i,j,k,l,m,n,p,q,r,s,c in rec:
  K=r+s; V=c*shp(i+l,j+m,r,s)
  if p+q+K==8:
   d=gh(r+1)*gh(s+1)*gh(4-K)/gh(7)
   reg[p,q]+=V*d
  if K not in (5,6,7) or p+q not in (2,3):continue
  if p+q==2 and K==5:continue
  d=F({5:128,6:64,7:96}[K],135135)*factorial(5-r)*factorial(5-s)
  V*=d
  e,f=i+j+k+p,l+m+n+q
  key=p,q,e,f
  dct[key+("0",)]+=V
  if p+q==2:
   D0=F(9,2)-K
   jp=-(r+D0)+F((6-r)*(6-s))/(1+D0)
   dct[key+("1",)]+=V*(a*jp-(j+m))
   for key0,x in [('i',i),('j',j),('l',l),('m',m)]:dct[key+(key0,)]+=a*x*V
 RR,A,S,u,X,Y=ring("a s u X Y",QQ)
 tos=lambda v:RR.from_dict({(i,0,0,0,0):c for (i,),c in v.items()})
 P=RR.zero
 for p,q,e,f in sorted(set(k[:4] for k in dct)):
  g=lambda k:tos(dct[p,q,e,f,k])
  shape=u**p*(1-u)**q
  if p+q==3:P+=A*shape*S**e*(1-S)**f*g("0")
  else:
   assert not g("0")
   P+=shape*(S**e*(1-S)**f*g("1")
            +X*(S**(e-1)*(1-S)**f*g("i")-S**e*(1-S)**(f-1)*g("l"))
            +Y*(S**(e-1)*(1-S)**f*g("j")-S**e*(1-S)**(f-1)*g("m")))
 print("universal cubic normal source terms",len(P),flush=True)
 assert not P
 RP=sum((tos(c)*u**p*(1-u)**q for (p,q),c in reg.items()),RR.zero)
 RV=sum((c*F(factorial(9-p-q))/gh(5-p)/gh(5-q) for (p,q),c in reg.items()),R.zero)
 print("regular degree-eight term count",len(RP),"tilted scalar terms",len(RV),"scalar",RV,flush=True)
 
 assert not RP and not RV

cubic_and_regular()
def singular_quartic():
 from fractions import Fraction as F
 from collections import defaultdict,Counter
 from functools import lru_cache
 from math import factorial,prod
 from sympy.polys.domains import QQ_I as Z
 from sympy.polys.rings import ring
 R,u,v=ring("u v",Z)
 a=Z(0,1);C=1+a;b=-a/C
 rows=Rows
 @lru_cache(None)
 def gh(n):
  if n==0:return F(1)
  if n>0:return (F(n)-F(1,2))*gh(n-1)
  return gh(n+1)/(F(n)+F(1,2))
 def rf(x,n):return prod((x+j for j in range(n)),start=F(1))
 def bn(x,n):return rf(x-n+1,n)/factorial(n)
 @lru_cache(None)
 def ang(k,l,n,kind):
  q=k+l;d=F(9,2)-q
  if kind=="sing":
   init=F(factorial(5-k)*factorial(5-l))*gh(q-5)/gh(7)
   A,B,C0,e=F(6-k),F(6-l),1+d,-k-d
  else:
   init=gh(k+1)*gh(l+1)*gh(4-q)/gh(7)
   A,B,C0,e=F(k)+F(3,2),F(l)+F(3,2),1-d,-k
  return init*sum(rf(A,j)*rf(B,j)*bn(e-j,n-j)/(rf(C0,j)*factorial(j)) for j in range(n+1))
 def pw0(q0,q1,q2,k,h):
  if h==0:return q0**k
  if h==1:return k*q0**(k-1)*q1 if k else R.zero
  return (k*q0**(k-1)*q2 if k else R.zero)+(k*(k-1)//2*q0**(k-2)*q1*q1 if k>=2 else R.zero)
 @lru_cache(None)
 def shape(a0,b0,p,d,v):return a0**p*b0**d*v
 for s0 in (F(1,2),):
  h0=1-s0
  x=u-v;y=(u-v)/2+Z(0,F(1,2))*(u+v-2*s0)
  r0=a*b*x*y
  ell=a/C*x+y
  U=(s0*u,s0*ell+r0,a/C*x*y)
  V=(h0*(1-u),-h0*ell+r0,a/C*x*y)
  @lru_cache(None)
  def stars(p,q,h):
   return sum((pw0(*U,p,i)*pw0(*V,q,h-i) for i in range(h+1)),R.zero)
  @lru_cache(None)
  def jet(i,j,l,m,d,h):
   if not h:return R.one
   E=(i,j,l,m,d);L=(x/s0,y/s0,-x/h0,-y/h0,R(0)-1/a)
   v=sum((e*x for e,x in zip(E,L)),R.zero)
   if h==1:return v
   return (v*v-sum((e*x*x for e,x in zip(E,L)),R.zero))/2
  for kind,g in [('sing',4),('reg',9)]:
   # Aggregate numerator/rate jets BEFORE polynomial multiplication.
   A=defaultdict(lambda:Z.zero)
   for (i,j,k,l,m,n,p,q,r,s),c in rows.items():
    d=g-p-q-(0 if kind=="sing" else r+s)
    if not 0<=d<=2:continue
    c=c*a**(i+l)*b**(j+m)*C**(r-s)*s0**(i+j+k)*h0**(l+m+n)
    for h in range(d+1):
     v0=ang(r,s,h,kind)
     for h0q in range(d-h+1):
      A[p,q,d-h-h0q,i,j,l,m,j+m,h0q]+=c*v0
   G=R.zero
   for (p,q,ns,i,j,l,m,d,h),c in A.items():
    if c:G+=c*stars(p,q,ns)*jet(i,j,l,m,d,h)
   P=R.zero
   for (m,n),c in G.items():P+=c*u**m*((2-u)**(n+1)-(-u)**(n+1))/(n+1)
   val=sum(c*factorial(9-m)/(gh(5-m)*gh(5)) for (m,_),c in P.items())
   print(kind,'s',s0,'combined source polynomial',G,'TILTED MASTER',val,flush=True)
 
   if kind=="sing":
    expected=Z(F(-11,8386560),F(-11,8386560))*(u**4+(1-u)**4)
    assert G==expected and val==Z(F(-11,257985),F(-11,257985))
    print("actual epsilon^-1/2 tilted localized coefficient at s=1/2 = 45056*sqrt(2)/257985")
   else:
    assert max(n for m,n in G)==1
    assert val==Z(F(-109,22579200),F(-181,22579200))
    assert F(2**12,22579200)==F(2,11025)
    print("actual tilted finite shift at s=1/2 = 2*pi*(109+181i)/11025")

singular_quartic()
