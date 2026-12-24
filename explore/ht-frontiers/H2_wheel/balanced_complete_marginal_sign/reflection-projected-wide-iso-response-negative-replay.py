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
const={ (e[3],e[5]):Cterm(e[3],e[5]) for e in Qsym}
L=lcm(*(v.denominator for c in const.values() for v in c))
const={k:tuple(int(L*c) for c in cs) for k,cs in const.items()}
rr,u,v,w=ring('u,v,w',ZZ)
S0=u*v+u*w+v*w
@lru_cache(None)
def star(k):
 M=sum(k);v0=S0**(M-4)
 return [(tuple(e[i]+5-k[i] for i in range(3)),c) for e,c in v0.items()]
K={}
for e,c in Qsym.items():
 a,b=const[e[3],e[5]];a*=c;b*=c
 if not (a or b):continue
 for t,x in star((e[1],e[0],e[4])):
  for z,y in star((e[2],e[7],e[6])):
   key=(t[0],z[0],t[1],z[1],t[2],z[2],e[3]-e[5])
   p0,p1=K.get(key,(0,0));K[key]=(p0+a*x*y,p1+b*x*y)
K={k:v for k,v in K.items() if any(v)}
D=[max(k[j]+k[j+1] for k in K) for j in (0,2,4)]
print('iso-T factorized Bernstein basis',len(K),D,flush=True)
# t=(a+1)/2, a=2t-1, b=2/t-1, ab+a+b=3.
# Multiply by t^30 before taking the shape envelope.
# Exact signed Kronecker encoding, with global non-aliasing guard.
PK={}
Bnd=sum(max(map(abs,ab))*4**sum(k[:4])*2**(60+sum(D)-sum(k[:6])) for k,ab in K.items())
bits=Bnd.bit_length()+2; base=2**bits; mask=base-1
assert 2*Bnd<base
@lru_cache(None)
def encoded(n,m,d):return (1+3*base)**n*(1-3*base)**m*(1-base)**(30-n-d)*(1+base)**(30-m+d)
for k,(a,b) in K.items():
 n=k[0]+k[1];m=k[2]+k[3];j=k[6]
 assert min(30-n-j,30-m+j)>=0
 pp=encoded(n,m,j);A=a*pp;B=b*pp
 key=k[:6];q,r=PK.get(key,(0,0));PK[key]=q+A,r+B
for deg in D:
 new={}
 for k,(a,b) in PK.items():
  for j in range(deg-k[0]-k[1]+1):
   key=(*k[2:],k[0]+j)
   q,r=new.get(key,(0,0));f=comb(deg-k[0]-k[1],j)
   new[key]=q+f*a,r+f*b
 PK=new
 print('packed shape homogenization',deg,len(PK),flush=True)
def decode(q):
 r={};j=0
 while q:
  t=q&mask
  if t>=base//2:t-=base
  if t:r[j,]=t
  assert abs(t)<=Bnd
  q=(q-t)>>bits;j+=1
  assert j<=100
 return r
PK={k:tuple(map(decode,v)) for k,v in PK.items()}
K=PK
print('iso-T shape polys',len(K),max(len(p) for v in K.values() for p in v),flush=True)
# Enclose sqrt(3)^(-1) and pi together by outward exact rationals.
lo=(F(10**20,173205080756887729353),F(314159265358979323846,10**20))
hi=(F(10**20,173205080756887729352),F(314159265358979323847,10**20))
assert lo[0]**2<=F(1,3)<=hi[0]**2
def _alt(inv,n):
 a=sum(F((-1)**k,(2*k+1)*inv**(2*k+1)) for k in range(n))
 b=a+F((-1)**n,(2*n+1)*inv**(2*n+1))
 return min(a,b),max(a,b)
a,b=_alt(5,30);c,d=_alt(239,15)
assert lo[1]<16*a-4*d<16*b-4*c<hi[1]
radius=F(1,256)
assert 0<radius<F(1,3)
p0=F(13,2)
err=8*radius+34*radius**2+72*radius**3+81*radius**4
AV=p0*(34*radius**2+81*radius**4)+p0*(p0+1)/2*(1-err)**(-9)*err**2
OD=p0*(1-err)**(-8)*(8*radius+72*radius**3)
def bounds(v):
 def inner(w):
  return (sum(c*(lo[i] if c>=0 else hi[i]) for i,c in enumerate(w)),sum(c*(hi[i] if c>=0 else lo[i]) for i,c in enumerate(w)))
 h0,h1=inner(tuple(p.get((0,),0) for p in v))
 even=odd=0
 for d in range(1,max(max(p,default=(0,))[0] for p in v)+1):
  z=max(map(abs,inner(tuple(p.get((d,),0) for p in v))))*radius**d
  if d%2:odd+=z
  else:even+=z
 return h1+even+AV*(max(abs(h0),abs(h1))+even)+OD*odd
BOUNDS={k:bounds(v) for k,v in K.items()}
GMIN=GMAX=F(1)
from functools import lru_cache
Q0=lcm(*(x.denominator for x in lo+hi))
Q0=lcm(Q0,*(z.denominator for z in BOUNDS.values()))
for d in D: Q0*=lcm(*(comb(d,k) for k in range(d+1)))
# Any actual coefficient is bounded above by this integer multiple of the common factor.
def den(k):return __import__('math').prod(comb(d,j) for d,j in zip(D,k))
B0={k:int(v*Q0/den(k)) for k,v in BOUNDS.items()}
assert all(F(B0[k],Q0)==v/den(k) for k,v in BOUNDS.items())
S0=[range(d+1) for d in D]
def split_B(B,axis):
 L={};R={};D0=D[axis]
 for ij in product(*(S0[j] for j in range(3) if j!=axis)):
  def key(k):return tuple(list(ij[:axis])+[k]+list(ij[axis:]))
  curr=[B.get(key(k),0) for k in S0[axis]]
  for lev in range(D0+1):
   L[key(lev)]=curr[0]<<(D0-lev)
   R[key(D0-lev)]=curr[-1]<<(D0-lev)
   curr=[a+b for a,b in zip(curr,curr[1:])]
 return L,R
from itertools import combinations
from math import isqrt,prod
from fractions import Fraction as F
Dfac=prod(d+1 for d in D)
S=lambda x:sum(x[i]*x[j] for i,j in combinations(range(3),2))
def sqrtB(a):
 Z=10**28;n=isqrt(a.numerator*Z*Z//a.denominator)
 return F(n,Z),F(n+1,Z)
def weight(a,up):
 assert a>0
 x,y=sqrtB(a)
 return (1/x if up else 1/y)/a**6
@lru_cache(None)
def frac_beta(u,m):
 v=1/u
 for k in range(1,m):v*=k/(u+k)
 return v
def singular(B,low,high,sg):
 # If S of bright-side coordinates vanishes at a corner, reflect them first for S2.
 Kbase=tuple(1-q for q in high) if sg else low
 Hbase=tuple(1-q for q in low) if sg else high
 assert S(Kbase)==0
 width=[b-a for a,b in zip(Kbase,Hbase)]
 assert max(width)==min(width)
 delta=width[0]
 side=[i for i,v in enumerate(Kbase) if not v]
 if len(side)==3:
  other=S([1-v for v in Hbase]);assert other>0
  factor=weight(other*delta**2*GMIN**2,True)
  val=F()
  for k,c in B.items():
   if c<=0:continue
   h=tuple(D[i]-u for i,u in enumerate(k)) if sg else k
   val0=F()
   for a,b,d in permutations(range(3)):
    Z0=F(h[a]+h[b]+h[d]+3)-13
    Z1=F(h[b]+h[d]+2)-F(13,2)
    Z2=h[d]+1
    assert min(Z0,Z1,Z2)>0,(k,h,Z0,Z1)
    val0+=frac_beta(Z0,D[a]-h[a]+1)/(Z1*Z2)
   val+=c*den(k)*val0
  return factor*val
 if len(side)==2:
  i,j=side;k=next(q for q in range(3) if q not in side)
  other=S([1-v for v in Hbase]);assert other>0
  factor=weight(other*delta*Kbase[k]*GMIN**2,True);val=F()
  for m,c in B.items():
   if c<=0:continue
   h=tuple(D[q]-u for q,u in enumerate(m)) if sg else m
   a,b=h[i]+1,h[j]+1;L=F(a+b)-F(13,2)
   assert L>0,(m,a,b,L)
   val+=c*comb(D[i],m[i])*comb(D[j],m[j])*(frac_beta(L,D[i]-h[i]+1)/b+frac_beta(L,D[j]-h[j]+1)/a)/(D[k]+1)
  return factor*val
 assert False
def eval_box(B,low,high,parts):
 U=prod(hi-lo for lo,hi in zip(low,high))
 slo,shi=S(low),S(high)
 tlo,thi=S([1-q for q in high]),S([1-q for q in low])
 corners=list(product(*zip(low,high)))
 a=[(S(z),S([1-v for v in z])) for z in corners]
 d0=min(x*y for x,y in a)  # separate concavity, minimum at a vertex
 d1=min(shi*thi,max(x+y for x,y in a)**2/4) # AMGM and multilinearity of S1+S2
 assert (d0==0)==(slo*tlo==0)
 neg=sum(q for q in B.values() if q<0)
 p=sum(q for q in B.values() if q>0)
 # In regular boxes integrate Bernstein coefficients exactly against the constant bounds for the common factor.
 if p and not d0:
  upper=singular(B,low,high,not tlo)
 else:
  upper=F(p,Dfac)*weight(d0*GMIN**2,True) if p else F()
 lower=F(neg,Dfac)*weight(d1*GMAX**2,False) if neg else F()
 return (upper+lower)*U/(Q0*2**sum(D[j]*parts[j] for j in range(3))),upper>0
def rec(B,low,high,n,cut,parts,sole=None):
 if n%3==0 and n:
  val,unc=eval_box(B,low,high,parts)
  if n==cut or (not unc and n>=9):
   return val
 i=n%3;A=list(low);C=list(high);mid=(A[i]+C[i])/2;A[i]=C[i]=mid
 L,R=split_B(B,i)
 ps=list(parts);ps[i]+=1
 return rec(L,low,C,n+1,cut,ps)+rec(R,A,high,n+1,cut,ps)
for cut in (12,):
 ans=rec(B0,[F(0)]*3,[F(1)]*3,0,cut,[0]*3)/L
 print('symmetric iso T fibre',radius,cut,float(ans),ans < -F(1,100000),flush=True)
 if ans<-F(1149,100000):
  print('OUTWARD EVEN-PROJECTED UPPER',-F(1149,100000),flush=True)
  break
else: raise AssertionError('NO SIGN')
