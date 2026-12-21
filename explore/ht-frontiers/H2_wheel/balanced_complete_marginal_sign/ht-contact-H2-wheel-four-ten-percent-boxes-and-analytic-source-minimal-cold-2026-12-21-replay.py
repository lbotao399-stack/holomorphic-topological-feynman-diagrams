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

K={}
for (i,j,k,l,m,n,p,q,r,s),c in Rows.items():
 if not c:continue
 for t,x in UE[p]:
  for z,y in VE[q]:
   v=(i+t[0],l+z[3],j+t[1],m+z[4],k+t[2],n+z[5],r,s)
   K[v]=K.get(v,0)+c*x*y
K={k:c for k,c in K.items() if c}


from heapq import heappush,heappop
from itertools import product,permutations,count
from math import isqrt,prod,lcm
from collections import Counter
D=[max(k[j]+k[j+1] for k in K) for j in (0,2,4)]
INT=1<<260
K0=10**55
P123=((0,1),(0,2),(1,2))
corners=list(product((0,1),repeat=3))
P3=prod(d+1 for d in D);P4=prod(d+2 for d in D)
def iup(m):return -((-m.numerator*INT)//m.denominator)
@lru_cache(None)
def wt(x,up):
 assert x>0
 R=1<<75;n=isqrt(x.numerator*R*R//x.denominator)
 return F(R,n if up else n+1)/x**5
@lru_cache(None)
def Beta(H,J):
 v=1/H
 for j in range(1,J):v*=j/(H+j)
 return v
def abnd(x):
 if x>F(1,2):
  assert x<=1
  f,g=abnd((1-x)/(1+x));l,u=pib()
  return l/4-g,u/4-f
 a=sum((-1)**j*x**(2*j+1)/F(2*j+1) for j in range(76));return a,a+x**153/153
@lru_cache(None)
def pib():
 a,b=abnd(F(1,5));d,e=abnd(F(1,239));return 16*a-4*e,16*b-4*d
def phi(T):
 if T>=1:
  s=1/T;n=isqrt(s.numerator*K0*K0//s.denominator)
  l,u=abnd(F(n,K0))[0],abnd(min(F(1),F(n+1,K0)))[1]
  return l*F(K0,n+1),u*F(K0,n)
 n=isqrt(T.numerator*K0*K0//T.denominator)
 l,u=abnd(F(n,K0))[0],abnd(min(F(1),F(n+1,K0)))[1]
 p,q=pib()
 return F(n,K0)*(p/2-u),F(n+1,K0)*(q/2-l)
def setup(a,b):
 T=a+b+a*b;ll,hh=phi(T)
 J={r:ch(*r,a,b) for r in {e[6:] for e in K}}
 Q=defaultdict(lambda:(F(),F()))
 W={(i,j):a**i*b**j for i,j in {(e[0]+e[1],e[2]+e[3]) for e in K}}
 for e,c in K.items():
  x,y=e[0]+e[1],e[2]+e[3];f=c*W[x,y];r,s=J[e[6:]]
  u,v=Q[e[:6]];Q[e[:6]]=u+f*r,v+f*s
 # clear exact rational leading coefficients before split Bernstein elevation.
 L=lcm(*(z.denominator for pair in Q.values() for z in pair))
 Q={e:tuple(int(z*L) for z in v) for e,v in Q.items()}
 for d in D:
  H={}
  for (i,j,*k),(u,v) in Q.items():
   for r in range(d-i-j+1):
    e=(*k,i+r);a,b=H.get(e,(0,0));w=comb(d-i-j,r);H[e]=a+w*u,b+w*v
  Q=H
 B={}
 L0=lcm(ll.denominator,hh.denominator)
 d0,d1=int(ll*L0),int(hh*L0)
 Q0=lcm(*(comb(D[0],i)*comb(D[1],j)*comb(D[2],k) for i,j,k in Q))*L*L0
 for e,(u,v) in Q.items():
  f=Q0//(L*L0*prod(comb(d,j) for d,j in zip(D,e)))
  B[e]=(f*max(u*L0+v*d0,u*L0+v*d1),f*max(-u*L0-v*d0,-u*L0-v*d1))
 return B,Q0
def split1(z):
 d=len(z)-1;L=[0]*(d+1);R=[0]*(d+1)
 for k in range(d+1):
  L[k]=z[0]<<(d-k);R[d-k]=z[-1]<<(d-k)
  z=[a+b for a,b in zip(z,z[1:])]
 return L,R
def bsplit(B,axis):
 L={};R={};d=D[axis]
 for ij in product(*(range(D[j]+1) for j in range(3) if j!=axis)):
  def key(i):return tuple(list(ij[:axis])+[i]+list(ij[axis:]))
  v=[B.get(key(j),0) for j in range(d+1)]
  a,b=split1(v)
  for i in range(d+1):L[key(i)]=a[i];R[key(i)]=b[i]
 return L,R
from itertools import combinations
for parity in (0,1):
 n=[tuple(e[2*j+parity] for j in range(3)) for e in K]
 assert len(n)==115265 and min(sum(h) for h in n)==9
 assert [min(h[i]+h[j] for h in n) for i,j in combinations(range(3),2)]==[5,5,5]
print("source local analytic margins 9 and (5,5,5) in both orientations; compact L1",sum(abs(c) for c in K.values()),flush=True)

def proof(a,b,mode,cap,prepared=None,upper=None,norm=False):
 BB,Q0=setup(a,b) if prepared is None else prepared;B={e:v[mode] for e,v in BB.items()};weights=(a*b,a,b)
 c,d=(a,b) if upper is None else upper
 wu=(c*d,c,d)
 if norm:
  t=lambda a,b:a+b+a*b
  weights=(a*b/t(a,b),a/t(a,d),b/t(c,b))
  wu=(c*d/t(c,d),c/t(c,b),d/t(a,d))
 ww=lcm(*(v.denominator for v in wu));WI=tuple(int(v*ww) for v in wu)
 def star(X):return sum(c*X[i]*X[j] for (i,j),c in zip(P123,weights))
 def singular(B,lo,hi):
  dark=sum(t==1 for t in hi)>=2
  G=[1-v for v in hi] if dark else lo
  H=[1-v for v in lo] if dark else hi
  dh=[hi[i]-lo[i] for i in range(3)]
  ids=[i for i,u in enumerate(G) if not u];assert len(ids) in (2,3)
  f=star([1-v for v in H])
  W={}
  for i,j in enumerate(P123):W[j]=weights[i]
  if len(ids)==3:
   factor=wt(f*min(W[i,j]*dh[i]*dh[j] for i,j in P123),True);V=F()
   for k,c in B.items():
    if c<=0:continue
    h=tuple(D[i]-k[i] if dark else k[i] for i in range(3));v=F()
    for a,b,d in permutations(range(3)):
     H0=F(sum(h)+3)-11;H1=F(h[b]+h[d]+2)-F(11,2)
     assert min(H0,H1)>0
     v+=Beta(H0,D[a]-h[a]+1)/(H1*(h[d]+1))
    V+=c*prod(comb(D[j],k[j]) for j in range(3))*v
   return V*factor
  i,j=ids;k=next(r for r in range(3) if r not in ids)
  W={(i,j):v for (i,j),v in W.items()}|{(j,i):v for (i,j),v in W.items()}
  factor=wt(f*G[k]*min(W[i,k]*dh[i],W[j,k]*dh[j]),True);V=F()
  for q,c in B.items():
   if c<=0:continue
   h=tuple(D[j]-q[j] if dark else q[j] for j in range(3))
   a,b=h[i]+1,h[j]+1;H0=F(a+b)-F(11,2)
   assert H0>0
   V+=c*comb(D[i],q[i])*comb(D[j],q[j])*(Beta(H0,D[i]-h[i]+1)/b+Beta(H0,D[j]-h[j]+1)/a)/(D[k]+1)
  return V*factor
 Uv=[([int(i in p)+2*int(i in q) for i in range(3)],WI[j]*WI[k]) for j,p in enumerate(P123) for k,q in enumerate(P123)]
 def evalbox(B,lo,hi,parts):
  ar=prod(b-a for a,b in zip(lo,hi));scale=Q0*2**sum(d*p for d,p in zip(D,parts))
  dp=[star(X)*star([1-v for v in X]) for X in product(*zip(lo,hi))]
  pos=F();neg=F()
  if min(dp)==0:pos=singular(B,lo,hi)
  else:
   w=[wt(d,True) for d in dp];aa=[0]*8
   for e,c in B.items():
    if c<=0:continue
    for j,k in enumerate(corners):aa[j]+=c*prod(e[i]+1 if k[i] else D[i]+1-e[i] for i in range(3))
   pos=sum(c*l for c,l in zip(aa,w))/(P3*P4)
  nn=sum(c for c in B.values() if c<0)
  if nn:
   E=[];ds=1
   for d,p,u in zip(D,parts,lo):
    S=(D0:=d+2)*(1<<p);U=int(u*(1<<p))*D0
    denom=S*S*(d+3);ds*=denom
    E.append([(denom,(U+i+1)*S*(d+3),(S-U-i-1)*S*(d+3),
       (U+i+1)*(S-U-i-1)*(d+3)-(i+1)*(d+1-i)) for i in range(d+1)])
   cc=0
   for e,c in B.items():
    if c>=0:continue
    P,Q,R=(E[j][i] for j,i in enumerate(e))
    v=sum(w*P[m[0]]*Q[m[1]]*R[m[2]] for m,w in Uv)
    cc+=c*v
   m=F(cc,nn*ds*ww**2);assert m>0
   neg=F(nn,P3)*wt(m,False)
  return iup((pos+neg)*ar/scale)
 H=[];sq=count();M=0;vol=F()
 def add(q,l,h,k):
  nonlocal M,vol
  vv=evalbox(q,l,h,k);M+=vv;vol+=prod(b-a for a,b in zip(l,h))
  if vv>0 or max(k)<3:heappush(H,(-vv,next(sq),q,l,h,k))
 def cut(q,l,h,k,ax):
  lr=list(l);hl=list(h);lr[ax]=hl[ax]=(l[ax]+h[ax])/2
  a,b=bsplit(q,ax);ks=list(k);ks[ax]+=1
  return [(a,l,hl,ks),(b,lr,h,ks)]
 def oct(q,l,h,k):
  S=[(q,l,h,k)]
  for j in range(3):S=[w for t in S for w in cut(*t,j)]
  return S
 for z in oct(B,[F(0)]*3,[F(1)]*3,[0]*3):add(*z)
 for t in range(cap):
  assert vol==1
  if M<0 or not H:return M,t
  v,_,q,l,h,k=heappop(H)
  M+=v;vol-=prod(b-a for a,b in zip(l,h))
  if min(star(X)*star([1-y for y in X]) for X in product(*zip(l,h)))==0:
   rate=[a,b,F(1)]
   i=max(range(3),key=lambda i:(h[i]-l[i])*rate[i])
  else:
   i=max(range(3),key=lambda i:(h[i]-l[i])/max(F(1,32),min(l[i],1-h[i])))
  for z in cut(q,l,h,k,i):add(*z)
 return M,cap

from sympy.polys.rings import ring
from sympy.polys.domains import QQ
from math import prod
# Centered analytic numerator jets; relative perturbation box |A|,|B|<=epsilon.
def setup_box(a,b,eps,N=8):
 ff=lambda c:F(int(c.numerator),int(c.denominator))
 R=F(1,5)
 assert 0<eps<F(1,2)
 assert F(121,90)**7<8 and F(27,20)**11<36 and F(11,10)**8<3 and F(11,10)**28<15
 assert max(sum(e[:6]) for e in K)<=28 and max(k+l for k,l in groups)<=7
 assert max(min(k,l) for k,l in groups)<=4
 print('controlled degrees',max(k+l for k,l in groups),max(sum(e[:6]) for e in K),len(K),flush=True)
 dx,u,v=ring('u v',QQ);E=dx.one
 A=a*(1+u);B=b*(1+v);T=A+B+A*B;B0=1+B;C0=1+A
 Tc=a+b+a*b;lo,hi=phi(Tc)
 angden=1<<200
 lo=F(lo.numerator*angden//lo.denominator,angden);hi=F(-((-hi.numerator*angden)//hi.denominator),angden)
 def keep(F0):
  return dx.from_dict({k:c for k,c in F0.items() if sum(k)<=N})
 def mul(X,Y):return keep(X*Y)
 def pws(X,m):
  P=[E]
  for _ in range(m):P.append(mul(P[-1],X))
  return P
 PT,PB,PC=pws(T,18),pws(B0,15),pws(C0,14)
 TG=pws(T-Tc,N)
 def invfive(D):
  return sum(((-1)**j*comb(4+j,j)*q for j,q in enumerate(pws(D,N))),dx.zero)
 Kremove=mul(mul(invfive((T-Tc)/Tc),invfive((B0-1-b)/(1+b))),invfive((C0-1-a)/(1+a)))
 S0=dx.zero;S1=dx.zero
 a0,b0=F(),F(1)
 for n in range(N+1):
  S0+=a0*TG[n];S1+=b0*TG[n]
  rhs=-Tc/(1+Tc) if n==0 else F((-1)**n)/(1+Tc)**(n+1)
  a0,b0=((1-2*n)*a0+rhs)/(2*Tc*(n+1)),((1-2*n)*b0)/(2*Tc*(n+1))
 @lru_cache(None)
 def ANG(k,l):
  p=q=dx.zero
  al=F(3,2)+k;be=1/al
  for h in range(1,6-k):be*=h/(al+h)
  M,N0=k+1,l+1
  for h in range(7-N0):
   z0=2*be*comb(6-N0,h)*(-1)**h
   for j in range(N0+h+1):
    XX,YY=ipow(7-M-j);c=z0*comb(N0+h,j)*(-1)**(N0+h-j);n=k+l+h
    for f,d,g in XX:p+=c*f*mul(mul(PT[n+d],PB[l-k+5+g]),PC[5+g])
    if YY:q+=c*YY*mul(mul(PT[n],PB[l-k+5]),PC[5])
  pp,qq=ch(k,l,a,b)
  assert (ff(p.get((0,0),0)),ff(q.get((0,0),0)))==(pp,qq)
  return mul(p+mul(q,S0),Kremove),mul(mul(q,S1),Kremove),max(pp+qq*lo,pp+qq*hi)

 # Remove a positive outer monomial, chosen from the exact first jet
 # at the midpoint of split space; this cannot change any member's sign.
 A0=defaultdict(int)
 for e,c in K.items():
  kk=(e[6],e[7],e[0]+e[1],e[2]+e[3])
  A0[kk]+=c<<(28-sum(e[:6]))
 mx0=mx1=mx2=F();mid=(lo+hi)/2
 for (k,l,i,j),c in A0.items():
  if not c:continue
  P,Q,_=ANG(k,l)
  cc=c*a**i*b**j
  p0=ff(P.get((0,0),0))+mid*ff(Q.get((0,0),0))
  mx0+=cc*p0
  mx1+=cc*(i*p0+ff(P.get((1,0),0))+mid*ff(Q.get((1,0),0)))
  mx2+=cc*(j*p0+ff(P.get((0,1),0))+mid*ff(Q.get((0,1),0)))
 r,s=(round(mx1/mx0),round(mx2/mx0)) if mx0 else (0,0)
 # Bound the discretionary normalization powers for predictable numerics.
 r,s=(max(-30,min(30,j)) for j in (r,s))
 print('positive scaling exponents',r,s,flush=True)
 def gp(z,p,v):
  ex=1;L={}
  for n in range(N+1):
   L[(n,0) if v==0 else (0,n)]=z**p*ex
   ex=ex*(p-(r if v==0 else s)-n)//(n+1)
  return dx.from_dict(L)
 P0=[gp(a,i,0) for i in range(29)]
 P1=[gp(b,i,1) for i in range(29)]

 keys=[(i,j) for i in range(N+1) for j in range(N+1-i)]
 L=1<<245
 def floor(x):return int(x.numerator*L//x.denominator)
 def ceil(x):return -floor(-x)
 c1=(a+b+2*a*b)/Tc;c2=a*b/Tc;va=b/(1+b)
 rad=c1*eps+c2*eps**2
 assert 0<rad<1
 @lru_cache(None)
 def positive_pol(e,h):
  if e>=0:return [F(comb(e,i))*h**i if i<=e else F() for i in range(N+1)]
  return [F(comb(-e+i-1,i))*h**i for i in range(N+1)]
 @lru_cache(None)
 def rad_pol(n):
  w=[F(1)]
  for j in range(1,N+1):
   w.append((c1*(n+j-1)*w[-1]+(c2*(2*n+j-2)*w[-2] if j>1 else 0))/j)
  return w
 def polmul(P,Q):
  return [sum(P[k]*Q[j-k] for k in range(j+1)) for j in range(N+1)]
 def absolute_full(e,x):
  return (1+x)**e if e>=0 else (1-x)**e
 @lru_cache(None)
 def direct_tail(k,l,x,y):
  d,e,f=x-r,y-s,l-k;n=6-k
  P=polmul(polmul(positive_pol(d,F(1)),positive_pol(e,F(1))),polmul(positive_pol(f,va),rad_pol(n)))
  rem=absolute_full(d,eps)*absolute_full(e,eps)*absolute_full(f,va*eps)/(1-rad)**n-sum(c*eps**i for i,c in enumerate(P))
  assert rem>=0
  return rem
 epsp=[eps**sum(k) for k in keys]
 def jet(k,l,x,y):
  A,B,C=ANG(k,l);P=mul(P0[x],P1[y]);U,V=mul(A,P),mul(B,P)
  base=C*a**x*b**y;assert base>0
  row=[];er=ceil(base*direct_tail(k,l,x,y))
  for j,k in enumerate(keys):
   r,s=ff(U.get(k,0)),ff(V.get(k,0));a0,b0=sorted((r+s*lo,r+s*hi))
   un,vn=floor(a0),ceil(b0);m=(un+vn)//2
   row.append(m);e=max(m-un,vn-m)
   er+=-((-e*epsp[j].numerator)//epsp[j].denominator)
  return row+[er]
 js={kk:jet(*kk) for kk in {(e[6],e[7],e[0]+e[1],e[2]+e[3]) for e in K}}
 print('angular jets rounded',len(js),flush=True)
 JL=len(keys)+1;JT={};zeroi=[0]*JL
 for e,c in K.items():
  V=js[e[6],e[7],e[0]+e[1],e[2]+e[3]];k=e[:6];aa=JT.get(k,zeroi)
  acc=[x+c*y for x,y in zip(aa,V)]
  acc[-1]=aa[-1]+abs(c)*V[-1]
  JT[k]=acc
 del js
 for d in D:
  HH={}
  for (i,j,*e),x in JT.items():
   for h in range(d-i-j+1):
    p=(*e,i+h);c=comb(d-i-j,h);v=HH.get(p)
    if v is None:HH[p]=[c*b for b in x]
    else:
     for n,b in enumerate(x):v[n]+=c*b
  JT=HH
 Q0=1<<200;X={}
 for e,row in JT.items():
  d=L*prod(comb(z,j) for z,j in zip(D,e))
  err=row[-1]
  for j in range(1,len(keys)):
   err+=-((-abs(row[j])*epsp[j].numerator)//epsp[j].denominator)
  x=row[0]
  X[e]=tuple(-((-Q0*n)//d) for n in (x+err,-x+err))
 return X,Q0


for a,b in [(F(2),F(7,2)),(F(2,3),F(5,6))]:
 ep=F(1,10);BB=setup_box(a,b,ep)
 V,N=proof(a*(1-ep),b*(1-ep),0,220,BB,(a*(1+ep),b*(1+ep)),norm=True)
 assert V<0
 print("certified full split rectangle ±10%",a,b,"refinements",N,flush=True)

def proof(a,b,mode,cap,prepared=None,upper=None,norm=False):
 BB,Q0=setup(a,b) if prepared is None else prepared;B={e:v[mode] for e,v in BB.items()};weights=(a*b,a,b)
 c,d=(a,b) if upper is None else upper
 wu=(c*d,c,d)
 if norm:
  t=lambda a,b:a+b+a*b
  weights=(a*b/t(a,b),a/t(a,d),b/t(c,b))
  wu=(c*d/t(c,d),c/t(c,b),d/t(a,d))
 ww=lcm(*(v.denominator for v in wu));WI=tuple(int(v*ww) for v in wu)
 if norm:
  def rate(A,B):
   T=A+B+A*B
   return A*B/T,A/T,B/T
  P=(rate(a,b),rate(c,b),rate(c,d),rate(a,d))
 else:
  P=(weights,)
 def star(X,W=weights):return sum(c*X[i]*X[j] for (i,j),c in zip(P123,W))
 def littleQ(M):
  # Pairing of two normalized 3-vectors in the exact weighted UV moment.
  def mat(x,y):
   return sum(x[i]*y[j]*M[3*i+j] for i in range(3) for j in range(3))
  def bil(x,y):return (mat(x,y)+mat(y,x))/2
  def plus(x,y,t=1):return tuple(a+t*b for a,b in zip(x,y))
  def in_poly(x):
   x0,x1,x2=x
   return (a*x2<=x0<=c*x2 and b*x1<=x0<=d*x1 and min(x)>=0)
  v=max(mat(x,x) for x in P)
  if len(P)==1:return mat(wu,wu)
  for x,y in zip(P,(*P[1:],P[0])):
   z=plus(y,x,-1);aa=mat(z,z);bb=bil(x,z)
   if aa:
    m=-bb/aa
    if 0<m<1:
     t=plus(x,z,m);v=max(v,mat(t,t))
  A=(F(1),F(0),F(-1));B=(F(0),F(1),F(-1));O=(F(0),F(0),F(1))
  K,J,L=mat(A,A),bil(A,B),mat(B,B)
  x,y=-bil(O,A),-bil(O,B)
  H=K*L-J*J
  if H:
   v0,v1=(L*x-J*y)/H,(K*y-J*x)/H
   p=(v0,v1,1-v0-v1)
   if in_poly(p):v=max(v,mat(p,p))
  return v
 def singular(B,lo,hi):
  dark=sum(t==1 for t in hi)>=2
  G=[1-v for v in hi] if dark else lo
  H=[1-v for v in lo] if dark else hi
  dh=[hi[i]-lo[i] for i in range(3)]
  ids=[i for i,u in enumerate(G) if not u];assert len(ids) in (2,3)
  f=star([1-v for v in H])
  W={}
  for i,j in enumerate(P123):W[j]=weights[i]
  if len(ids)==3:
   factor=wt(f*min(W[i,j]*dh[i]*dh[j] for i,j in P123),True);V=F()
   for k,c in B.items():
    if c<=0:continue
    h=tuple(D[i]-k[i] if dark else k[i] for i in range(3));v=F()
    for a,b,d in permutations(range(3)):
     H0=F(sum(h)+3)-11;H1=F(h[b]+h[d]+2)-F(11,2)
     assert min(H0,H1)>0
     v+=Beta(H0,D[a]-h[a]+1)/(H1*(h[d]+1))
    V+=c*prod(comb(D[j],k[j]) for j in range(3))*v
   return V*factor
  i,j=ids;k=next(r for r in range(3) if r not in ids)
  W={(i,j):v for (i,j),v in W.items()}|{(j,i):v for (i,j),v in W.items()}
  factor=wt(f*G[k]*min(W[i,k]*dh[i],W[j,k]*dh[j]),True);V=F()
  for q,c in B.items():
   if c<=0:continue
   h=tuple(D[j]-q[j] if dark else q[j] for j in range(3))
   a,b=h[i]+1,h[j]+1;H0=F(a+b)-F(11,2)
   assert H0>0
   V+=c*comb(D[i],q[i])*comb(D[j],q[j])*(Beta(H0,D[i]-h[i]+1)/b+Beta(H0,D[j]-h[j]+1)/a)/(D[k]+1)
  return V*factor
 Uv=[tuple(int(i in p)+2*int(i in q) for i in range(3)) for p in P123 for q in P123]
 def evalbox(B,lo,hi,parts):
  ar=prod(b-a for a,b in zip(lo,hi));scale=Q0*2**sum(d*p for d,p in zip(D,parts))
  dp=[min(star(X,w)*star([1-v for v in X],w) for w in P) for X in product(*zip(lo,hi))]
  pos=F();neg=F()
  if min(dp)==0:pos=singular(B,lo,hi)
  else:
   w=[wt(d,True) for d in dp];aa=[0]*8
   for e,c in B.items():
    if c<=0:continue
    for j,k in enumerate(corners):aa[j]+=c*prod(e[i]+1 if k[i] else D[i]+1-e[i] for i in range(3))
   pos=sum(c*l for c,l in zip(aa,w))/(P3*P4)
  nn=sum(c for c in B.values() if c<0)
  if nn:
   E=[];ds=1
   for d,p,u in zip(D,parts,lo):
    S=(D0:=d+2)*(1<<p);U=int(u*(1<<p))*D0
    denom=S*S*(d+3);ds*=denom
    E.append([(denom,(U+i+1)*S*(d+3),(S-U-i-1)*S*(d+3),
       (U+i+1)*(S-U-i-1)*(d+3)-(i+1)*(d+1-i)) for i in range(d+1)])
   cc=[0]*9
   for e,z in B.items():
    if z>=0:continue
    xx,yy,zz=(E[j][i] for j,i in enumerate(e))
    for j,(u,v,w) in enumerate(Uv):cc[j]+=z*xx[u]*yy[v]*zz[w]
   m=littleQ([F(z,nn*ds) for z in cc]);assert m>0
   neg=F(nn,P3)*wt(m,False)
  return iup((pos+neg)*ar/scale)
 H=[];sq=count();M=0;vol=F()
 def add(q,l,h,k):
  nonlocal M,vol
  vv=evalbox(q,l,h,k);M+=vv;vol+=prod(b-a for a,b in zip(l,h))
  if vv>0 or max(k)<3:heappush(H,(-vv,next(sq),q,l,h,k))
 def cut(q,l,h,k,ax):
  lr=list(l);hl=list(h);lr[ax]=hl[ax]=(l[ax]+h[ax])/2
  a,b=bsplit(q,ax);ks=list(k);ks[ax]+=1
  return [(a,l,hl,ks),(b,lr,h,ks)]
 def oct(q,l,h,k):
  S=[(q,l,h,k)]
  for j in range(3):S=[w for t in S for w in cut(*t,j)]
  return S
 for z in oct(B,[F(0)]*3,[F(1)]*3,[0]*3):add(*z)
 for t in range(cap):
  assert vol==1
  if M<0 or not H:return M,t
  v,_,q,l,h,k=heappop(H)
  M+=v;vol-=prod(b-a for a,b in zip(l,h))
  if min(star(X)*star([1-y for y in X]) for X in product(*zip(l,h)))==0:
   rate=[a,b,F(1)]
   i=max(range(3),key=lambda i:(h[i]-l[i])*rate[i])
  else:
   i=max(range(3),key=lambda i:(h[i]-l[i])/max(F(1,32),min(l[i],1-h[i])))
  for z in cut(q,l,h,k,i):add(*z)
 return M,cap

from sympy.polys.rings import ring
from sympy.polys.domains import QQ
from math import prod
# Centered analytic numerator jets; relative perturbation box |A|,|B|<=epsilon.
def setup_box(a,b,eps,N=10):
 ff=lambda c:F(int(c.numerator),int(c.denominator))
 R=F(1,5)
 assert 0<eps<F(1,2)
 assert F(121,90)**7<8 and F(27,20)**11<36 and F(11,10)**8<3 and F(11,10)**28<15
 assert max(sum(e[:6]) for e in K)<=28 and max(k+l for k,l in groups)<=7
 assert max(min(k,l) for k,l in groups)<=4
 print('controlled degrees',max(k+l for k,l in groups),max(sum(e[:6]) for e in K),len(K),flush=True)
 dx,u,v=ring('u v',QQ);E=dx.one
 A=a*(1+u);B=b*(1+v);T=A+B+A*B;B0=1+B;C0=1+A
 Tc=a+b+a*b;lo,hi=phi(Tc)
 angden=1<<200
 lo=F(lo.numerator*angden//lo.denominator,angden);hi=F(-((-hi.numerator*angden)//hi.denominator),angden)
 def keep(F0):
  return dx.from_dict({k:c for k,c in F0.items() if sum(k)<=N})
 def mul(X,Y):return keep(X*Y)
 def pws(X,m):
  P=[E]
  for _ in range(m):P.append(mul(P[-1],X))
  return P
 PT,PB,PC=pws(T,18),pws(B0,15),pws(C0,14)
 TG=pws(T-Tc,N)
 def invfive(D):
  return sum(((-1)**j*comb(4+j,j)*q for j,q in enumerate(pws(D,N))),dx.zero)
 Kremove=mul(mul(invfive((T-Tc)/Tc),invfive((B0-1-b)/(1+b))),invfive((C0-1-a)/(1+a)))
 S0=dx.zero;S1=dx.zero
 a0,b0=F(),F(1)
 for n in range(N+1):
  S0+=a0*TG[n];S1+=b0*TG[n]
  rhs=-Tc/(1+Tc) if n==0 else F((-1)**n)/(1+Tc)**(n+1)
  a0,b0=((1-2*n)*a0+rhs)/(2*Tc*(n+1)),((1-2*n)*b0)/(2*Tc*(n+1))
 @lru_cache(None)
 def ANG(k,l):
  p=q=dx.zero
  al=F(3,2)+k;be=1/al
  for h in range(1,6-k):be*=h/(al+h)
  M,N0=k+1,l+1
  for h in range(7-N0):
   z0=2*be*comb(6-N0,h)*(-1)**h
   for j in range(N0+h+1):
    XX,YY=ipow(7-M-j);c=z0*comb(N0+h,j)*(-1)**(N0+h-j);n=k+l+h
    for f,d,g in XX:p+=c*f*mul(mul(PT[n+d],PB[l-k+5+g]),PC[5+g])
    if YY:q+=c*YY*mul(mul(PT[n],PB[l-k+5]),PC[5])
  pp,qq=ch(k,l,a,b)
  assert (ff(p.get((0,0),0)),ff(q.get((0,0),0)))==(pp,qq)
  return mul(p+mul(q,S0),Kremove),mul(mul(q,S1),Kremove),max(pp+qq*lo,pp+qq*hi)

 # Remove a positive outer monomial, chosen from the exact first jet
 # at the midpoint of split space; this cannot change any member's sign.
 A0=defaultdict(int)
 for e,c in K.items():
  kk=(e[6],e[7],e[0]+e[1],e[2]+e[3])
  A0[kk]+=c<<(28-sum(e[:6]))
 mx0=mx1=mx2=F();mid=(lo+hi)/2
 for (k,l,i,j),c in A0.items():
  if not c:continue
  P,Q,_=ANG(k,l)
  cc=c*a**i*b**j
  p0=ff(P.get((0,0),0))+mid*ff(Q.get((0,0),0))
  mx0+=cc*p0
  mx1+=cc*(i*p0+ff(P.get((1,0),0))+mid*ff(Q.get((1,0),0)))
  mx2+=cc*(j*p0+ff(P.get((0,1),0))+mid*ff(Q.get((0,1),0)))
 r,s=(round(mx1/mx0),round(mx2/mx0)) if mx0 else (0,0)
 # Bound the discretionary normalization powers for predictable numerics.
 r,s=(max(-30,min(30,j)) for j in (r,s))
 print('positive scaling exponents',r,s,flush=True)
 def gp(z,p,v):
  ex=1;L={}
  for n in range(N+1):
   L[(n,0) if v==0 else (0,n)]=z**p*ex
   ex=ex*(p-(r if v==0 else s)-n)//(n+1)
  return dx.from_dict(L)
 P0=[gp(a,i,0) for i in range(29)]
 P1=[gp(b,i,1) for i in range(29)]

 keys=[(i,j) for i in range(N+1) for j in range(N+1-i)]
 L=1<<245
 def floor(x):return int(x.numerator*L//x.denominator)
 def ceil(x):return -floor(-x)
 c1=(a+b+2*a*b)/Tc;c2=a*b/Tc;va=b/(1+b)
 rad=c1*eps+c2*eps**2
 assert 0<rad<1
 @lru_cache(None)
 def positive_pol(e,h):
  if e>=0:return [F(comb(e,i))*h**i if i<=e else F() for i in range(N+1)]
  return [F(comb(-e+i-1,i))*h**i for i in range(N+1)]
 @lru_cache(None)
 def rad_pol(n):
  w=[F(1)]
  for j in range(1,N+1):
   w.append((c1*(n+j-1)*w[-1]+(c2*(2*n+j-2)*w[-2] if j>1 else 0))/j)
  return w
 def polmul(P,Q):
  return [sum(P[k]*Q[j-k] for k in range(j+1)) for j in range(N+1)]
 def absolute_full(e,x):
  return (1+x)**e if e>=0 else (1-x)**e
 @lru_cache(None)
 def direct_tail(k,l,x,y):
  d,e,f=x-r,y-s,l-k;n=6-k
  P=polmul(polmul(positive_pol(d,F(1)),positive_pol(e,F(1))),polmul(positive_pol(f,va),rad_pol(n)))
  rem=absolute_full(d,eps)*absolute_full(e,eps)*absolute_full(f,va*eps)/(1-rad)**n-sum(c*eps**i for i,c in enumerate(P))
  assert rem>=0
  return rem
 epsp=[eps**sum(k) for k in keys]
 def jet(k,l,x,y):
  A,B,C=ANG(k,l);P=mul(P0[x],P1[y]);U,V=mul(A,P),mul(B,P)
  base=C*a**x*b**y;assert base>0
  row=[];er=ceil(base*direct_tail(k,l,x,y))
  for j,k in enumerate(keys):
   r,s=ff(U.get(k,0)),ff(V.get(k,0));a0,b0=sorted((r+s*lo,r+s*hi))
   un,vn=floor(a0),ceil(b0);m=(un+vn)//2
   row.append(m);e=max(m-un,vn-m)
   er+=-((-e*epsp[j].numerator)//epsp[j].denominator)
  return row+[er]
 js={kk:jet(*kk) for kk in {(e[6],e[7],e[0]+e[1],e[2]+e[3]) for e in K}}
 print('angular jets rounded',len(js),flush=True)
 JL=len(keys)+1;JT={};zeroi=[0]*JL
 for e,c in K.items():
  V=js[e[6],e[7],e[0]+e[1],e[2]+e[3]];k=e[:6];aa=JT.get(k,zeroi)
  acc=[x+c*y for x,y in zip(aa,V)]
  acc[-1]=aa[-1]+abs(c)*V[-1]
  JT[k]=acc
 del js
 for d in D:
  HH={}
  for (i,j,*e),x in JT.items():
   for h in range(d-i-j+1):
    p=(*e,i+h);c=comb(d-i-j,h);v=HH.get(p)
    if v is None:HH[p]=[c*b for b in x]
    else:
     for n,b in enumerate(x):v[n]+=c*b
  JT=HH
 Q0=1<<200;X={}
 # Exact maximum of the degree-two Taylor part on the outer square.
 def maxsq(A,B,C,D,E):
  at=lambda u,v:A*u+B*v+C*u*u+D*u*v+E*v*v
  out=max(at(u,v) for u in (-1,1) for v in (-1,1))
  for e0 in (-1,1):
   if C:
    u=F(-(A+D*e0),2*C)
    if -1<u<1:out=max(out,at(u,e0))
   if E:
    v=F(-(B+D*e0),2*E)
    if -1<v<1:out=max(out,at(e0,v))
  det=4*C*E-D*D
  if det:
   u,v=F(D*B-2*E*A,det),F(D*A-2*C*B,det)
   if -1<u<1 and -1<v<1:out=max(out,at(u,v))
  return F(out)
 fq=eps.denominator**2
 m=tuple(keys.index(k) for k in [(1,0),(0,1),(2,0),(1,1),(0,2)])
 w=tuple(int(fq*epsp[k]) for k in m)
 for e,row in JT.items():
  d=L*prod(comb(z,j) for z,j in zip(D,e))
  v=[]
  for sg in (1,-1):
   err=row[-1]
   for j in range(1,len(keys)):
    if j in m:continue
    t=abs(row[j]) if any(k%2 for k in keys[j]) else max(0,sg*row[j])
    err+=-((-t*epsp[j].numerator)//epsp[j].denominator)
   M=maxsq(*(sg*row[k]*c for k,c in zip(m,w)))/fq
   err+=-((-M.numerator)//M.denominator)
   q=sg*row[0]+err
   v.append(-((-Q0*q)//d))
  X[e]=tuple(v)
 return X,Q0


for a,b in [(F(1,3),F(2)),(F(1,2),F(7))]:
 ep=F(1,10);BB=setup_box(a,b,ep)
 V,N=proof(a*(1-ep),b*(1-ep),0,220,BB,(a*(1+ep),b*(1+ep)),norm=True)
 assert V<0
 print("certified full split rectangle ±10%",a,b,"refinements",N,flush=True)
