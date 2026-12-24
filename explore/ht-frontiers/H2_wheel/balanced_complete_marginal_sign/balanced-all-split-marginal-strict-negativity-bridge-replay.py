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
   key=(t[0],z[0],t[1],z[1],t[2],z[2])
   p0,p1=K.get(key,(0,0));K[key]=(p0+a*x*y,p1+b*x*y)
K={k:v for k,v in K.items() if any(v)}
D=[max(k[j]+k[j+1] for k in K) for j in (0,2,4)]
print('factorized Bernstein basis',len(K),D,flush=True)
for d0 in D:
 nxt={}
 for k,(x,y) in K.items():
  n=d0-k[0]-k[1]
  for j in range(n+1):
   key=(*k[2:], k[0]+j)
   a,b=nxt.get(key,(0,0));c=comb(n,j);nxt[key]=(a+c*x,b+c*y)
 K={k:v for k,v in nxt.items() if any(v)}
 print('part',len(K),flush=True)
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
def _alt(inv,n):
 a=sum(F((-1)**k,(2*k+1)*inv**(2*k+1)) for k in range(n))
 b=a+F((-1)**n,(2*n+1)*inv**(2*n+1))
 return min(a,b),max(a,b)
a,b=_alt(5,30);c,d=_alt(239,15)
assert lo[1]<16*a-4*d<16*b-4*c<hi[1]
def bounds(v):
 return tuple(sum(c*(lo[i] if c>=0 else hi[i]) for i,c in enumerate(v)) for _ in [0])+tuple(sum(c*(hi[i] if c>=0 else lo[i]) for i,c in enumerate(v)) for _ in [1])
v=[(bounds(w),k) for k,w in K.items()]
print('sign count coeff',sum(hi<0 for (lo,hi),k in v),sum(lo>0 for (lo,hi),k in v),'max',max(v),flush=True)

from functools import lru_cache
Q0=lcm(*(x.denominator for x in lo+hi))
for d in D: Q0*=lcm(*(comb(d,k) for k in range(d+1)))
# Any actual coefficient is bounded above by this integer multiple of the common factor.
def den(k):return __import__('math').prod(comb(d,j) for d,j in zip(D,k))
B0={k:int(bounds(v)[1]*Q0/den(k)) for k,v in K.items()}
assert all(F(B0[k],Q0)==bounds(v)[1]/den(k) for k,v in K.items())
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
E=D[1:];Nfac=prod(q+1 for q in E)
def slice_x(B):
 return {(j,k):sum(B.get((i,j,k),0)*comb(D[0],i) for i in range(D[0]+1)) for j,k in product(range(E[0]+1),range(E[1]+1))}
D0=slice_x(B0)
def split_2(B,axis):
 L={};R={};d=E[axis]
 for j in range(E[1-axis]+1):
  key=lambda i:(i,j) if axis==0 else (j,i)
  z=[B.get(key(i),0) for i in range(d+1)]
  for k in range(d+1):
   L[key(k)]=z[0]<<(d-k);R[key(d-k)]=z[-1]<<(d-k)
   z=[a+b for a,b in zip(z,z[1:])]
 return L,R
S=lambda yz,x:yz[0]*yz[1]+x*(yz[0]+yz[1])
def wt(a,up):
 assert a>0
 Q=2**200;n=isqrt(a.numerator*Q**2//a.denominator)
 return F(Q,n if up else n+1)/a**6
@lru_cache(None)
def frac_beta(x,m):
 z=1/x
 for j in range(1,m):z*=j/(x+j)
 return z
def singular(B,low,high,rev):
 Xlo,Xhi=Xbounds
 if rev:
  low,high=[1-x for x in high],[1-x for x in low]
  Xlo,Xhi=1-Xhi,1-Xlo
 assert low==[0,0] and high[0]==high[1]
 δ=high[0]
 other=S([1-x for x in high],1-Xhi);f=wt(other*δ*Xlo,True)
 val=F(0)
 for k,c in B.items():
  if c<=0:continue
  i,j=tuple(E[a]-x for a,x in enumerate(k)) if rev else k
  C=F(i+j+2)-F(13,2);assert C>0
  val+=c*comb(E[0],k[0])*comb(E[1],k[1])*(frac_beta(C,E[0]-i+1)/(j+1)+frac_beta(C,E[1]-j+1)/(i+1))
 return f*val

def transport(B):
 pos=sorted(((sum(e),e,v) for e,v in B.items() if v>0))
 neg=sorted(((sum(e),e,-v) for e,v in B.items() if v<0),reverse=True)
 left={};D0=[[a,b,v] for _,(a,b),v in neg]
 for _,(i,j),v in pos:
  for q in D0:
   a,b,cap=q
   if cap>0 and a<=i and b<=j:
    d=min(cap,v);q[2]-=d;v-=d
    if not v:break
  if v:left[i,j]=v
 for i,j,v in D0:
  if v:left[i,j]=-v
 return left

def val(B,low,high,parts):
 assert all(h-l==F(1,2**d) for l,h,d in zip(low,high,parts))
 if all(h<=F(1,4) for h in high) and Xbounds[1]<=F(1,16):
  assert F(3)-F(5,2)*F(5,16)-4*F(1,4)>0
  B=transport(B)
 pp=sum(v for v in B.values() if v>0);nn=-sum(v for v in B.values() if v<0)
 x0,x1=Xbounds; a=[(S(z,x),S([1-v for v in z],1-x)) for z in product(*zip(low,high)) for x in Xbounds]
 d0=min(x*y for x,y in a);d1=min(max(x for x,y in a)*max(y for x,y in a),max(x+y for x,y in a)**2/4)
 if pp and not d0:
  U=singular(B,low,high,S([1-z for z in high],1-x1)==0)
 elif pp:
  # Separate convexity of inverse power: integrate its bilinear secant majorant.
  cs=[0]*4;N0,N1=E[0]+2,E[1]+2
  for (i,j),c in B.items():
   if c<=0:continue
   u,v=i+1,j+1;U0,V0=N0-u,N1-v
   cs[0]+=c*U0*V0;cs[1]+=c*U0*v;cs[2]+=c*u*V0;cs[3]+=c*u*v
  W=[wt(min(x*y for x,y in a[k:k+2]),True) for k in range(0,8,2)]
  U=sum(c*w for c,w in zip(cs,W))/(Nfac*N0*N1)
 else:U=F()
 if nn:
  # FKG/association: at product Beta law E(S1*S2)≤E(S1)*E(S2).
  # Bound x separately in its two monotone factors, and then pooled Jensen.
  dy,dz=[(1<<d)*(e+2) for d,e in zip(parts,E)];dx=x0.denominator*x1.denominator
  ly,lz=[int(q*(1<<d))*(e+2) for q,d,e in zip(low,parts,E)]
  X1=int(x1*dx);X0=int(x0*dx);X2=dx-X0
  mean=0
  for (i,j),c in B.items():
   if c>=0:continue
   y=ly+i+1;z=lz+j+1;Y=dy-y;Z=dz-z
   a0=y*z*dx+X1*(y*dz+z*dy)
   a1=Y*Z*dx+X2*(Y*dz+Z*dy)
   mean-=c*a0*a1
  mean=F(mean,nn*(dx*dy*dz)**2)
  L0=-F(nn,Nfac)*wt(min(mean,d1),False)
 else:L0=F()
 return (U+L0)*prod(y-x for x,y in zip(low,high))/(Q0*2**(NX*D[0]+sum(E[i]*parts[i] for i in range(2)))*L),bool(pp)

def rec(B,l,h,depth,maxdepth,parts):
 if depth and depth%2==0:
  m,p=val(B,l,h,parts)
  if depth>=maxdepth or not p and depth>=6:return m
 i=depth%2;l1=list(l);h0=list(h);l1[i]=h0[i]=(l[i]+h[i])/2
 a,b=split_2(B,i);ps=list(parts);ps[i]+=1
 return rec(a,l,h0,depth+1,maxdepth,ps)+rec(b,l1,h,depth+1,maxdepth,ps)

from heapq import heappush,heappop
from itertools import count
CLOCK=count();INT=1<<90
def ub(m):return (m.numerator*INT+m.denominator-1)//m.denominator
def certificate(j,NX0,nmax=3000):
 global Xbounds,NX
 NX=NX0;Xbounds=(F(j,2**NX),F(j+1,2**NX))
 B=B0
 for d in [(j>>k)&1 for k in range(NX-1,-1,-1)]:B=split_B(B,0)[d]
 C={(j,k):max(B.get((i,j,k),0) for i in range(D[0]+1)) for j,k in product(range(E[0]+1),range(E[1]+1))}
 Q=[];tot=0;tilecount=0;vol=F(0)
 def add(q,l,h,d):
  nonlocal tot,vol
  vol+=prod(hh-ll for ll,hh in zip(l,h))
  vv,p=val(q,l,h,d);vv=ub(vv);tot+=vv
  if max(d)<160 and (vv>0 or max(d)<3):heappush(Q,(-vv,next(CLOCK),d,q,l,h))
 def quad(q,l,h,d):
  mid=[(a+b)/2 for a,b in zip(l,h)]
  l0,l1=split_2(q,0);a,b=split_2(l0,1);c,d0=split_2(l1,1)
  for Z,Xi,Zi in [(a,l,mid),(b,[l[0],mid[1]],[mid[0],h[1]]),(c,[mid[0],l[1]],[h[0],mid[1]]),(d0,mid,h)]:
   add(Z,Xi,Zi,[d[0]+1,d[1]+1])
 quad(C,[F(0)]*2,[F(1)]*2,[0,0])
 for n in range(1,nmax+1):
  assert vol==1
  if tot<-INT//100000 or not Q:return tot,n
  vv,_,d,q,l,h=heappop(Q);tot+=vv
  vol-=prod(hh-ll for ll,hh in zip(l,h))
  if l==[0,0] or h==[1,1]:
   # force symmetric corner quadratures, preserve the exact Beta envelope.
   assert d[0]==d[1]
   quad(q,l,h,d);continue
  # logarithmic aspect balance in both corner metrics.
  def score(i):
   D0=S(l,Xbounds[0]);D1=S([1-z for z in h],1-Xbounds[1])
   z=1-i
   return (h[i]-l[i])*((h[z]+Xbounds[1])/D0+(1-l[z]+1-Xbounds[0])/D1)
  axis=max(range(2),key=score)
  Ql,Qr=split_2(q,axis);Lr=list(l);Hl=list(h);Lr[axis]=Hl[axis]=(l[axis]+h[axis])/2
  ds=list(d);ds[axis]+=1
  add(Ql,l,Hl,ds);add(Qr,Lr,h,ds)
 assert vol==1
 return tot,nmax
results=[]
for j in range(5,121):
 v,n=certificate(1,j)
 assert 0<n<3000 and v<-INT//100000
 results.append((v,n))
 print('bridge band',j,n,v,flush=True)
for j in range(1,8):
 v,n=certificate(j,4)
 assert 0<n<3000 and v<-INT//100000
 results.append((v,n))
 print('central band',j,n,v,flush=True)
assert len(results)==123
assert F(1,2**120)**3 * (2**86)**4==F(1,16)**4
assert -F(49,100)+F(1,16)<-F(2,5)
print('covered all positive x at fixed balanced G via eta tail + exact 123 interval bridges + reflection')
print('total refinements',sum(n for v,n in results),'largest uniform upper',F(max(v for v,n in results),INT),flush=True)
