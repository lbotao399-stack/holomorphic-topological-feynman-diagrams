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


from collections import Counter
from math import isqrt, factorial, prod
lo,hi=F(15,16),F(17,16);b0=F(128);R=F(16,15)
assert F(1)<R and hi<R and (1-F(1,1)/(lo+1)/(b0+1))**(-7)<2
def pol(e):return (e[1],e[0],e[4]),(e[2],e[7],e[6])
def exponent(e,u,v):
 k=e[3]
 return 23-2*k-2*sum(u)-2*v[1] if u[0]+u[2]<=4 else 14-2*k-2*u[1]-2*v[1]
lead={e:c for e,c in Qsym.items() if max(exponent(e,*pol(e)),exponent(e,*reversed(pol(e))))==6}
assert len(lead)==816 and sum(lead.values())==-34560 and max(lead.values())==-6
assert all(min(u[0]+u[2] for u in pol(e))>=5 for e in lead)
assert all(max(exponent(e,*pol(e)),exponent(e,*reversed(pol(e))))<=4 for e,c in Qsym.items() if c>0)
@lru_cache(None)
def pw(q,d,up):
 d=F(d);k=d.numerator//d.denominator;w=q**k
 if d.denominator==1:return w
 assert d.denominator==2 and q>0
 n=2**64;a=isqrt(q.numerator*n*n//q.denominator)
 return w*F(a+int(up),n)
@lru_cache(None)
def beta(a,b,up=True):
 a,b=F(a),F(b)
 assert min(a,b)>0
 if a.denominator==1:return F(factorial(int(a)-1))/prod(b+j for j in range(int(a)))
 if b.denominator==1:return beta(b,a,up)
 assert a.denominator==b.denominator==2
 def gp(z):
  n=int(z-F(1,2));return F(factorial(2*n),4**n*factorial(n))
 return gp(a)*gp(b)*F(22,7)/factorial(int(a+b)-1)

def ang(k,l,up):
 bb=beta(F(3,2)+k,6-k)*beta(F(3,2)+l,6-l)
 if up:
  Vz=1/(lo+1)/(b0+1)
  return pw(1-Vz,-F(3,2)-k,True)*(hi+1)**k*(1+hi/(1+hi)/b0)**l*bb
 return (lo+1-1/(b0+1))**k*bb

# Exact theta primitive constants; normalized tails are directed, not PSLQ.
from math import prod
Bint=beta
def _alt(inv,n):
 a=sum(F((-1)**k,(2*k+1)*inv**(2*k+1)) for k in range(n)); b=a+F((-1)**n,(2*n+1)*inv**(2*n+1))
 return tuple(sorted((a,b)))
a0,b1=_alt(5,120);c0,d1=_alt(239,70)
PI=(16*a0-4*d1,16*b1-4*c0)
S2=(pw(F(2),F(1,2),False),pw(F(2),F(1,2),True))
# H=atanh(1/sqrt(2))/sqrt(2) = sum_{m>=0} 2^(-m-1)/(2m+1).
N0=220
H0=sum(F(1,2**(m+1)*(2*m+1)) for m in range(N0))
HH=(H0,H0+F(1,2**N0*(2*N0+1)))
def directed(q,d,C,up):
 L,H=C
 return q+d*(H if (d>=0)==up else L)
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

from collections import Counter
def exponent(e,u,v):
 k=e[3]
 return 23-2*k-2*sum(u)-2*v[1] if u[0]+u[2]<=4 else 14-2*k-2*u[1]-2*v[1]
def tags(e):
 u,v=(e[1],e[0],e[4]),(e[2],e[7],e[6])
 return exponent(e,u,v),exponent(e,v,u)
lead={e:c for e,c in Qsym.items() if max(tags(e))==6}
print('leading supports',len(lead),Counter(1 if c>0 else -1 for c in lead.values()),sum(lead.values()),max(lead.values()))
print('leading tuples all bulk',all(e[1]+e[4]>=5 and e[2]+e[6]>=5 for e in lead))
print('positive exponent counts',sorted(Counter(max(tags(e)) for e,c in Qsym.items() if c>0).items()))
print('negative exponent counts',sorted(Counter(max(tags(e)) for e,c in Qsym.items() if c<0).items()))
print('high-set polynomial degree counts and signs',max(18-e[0]-e[3]-e[7] for e in Qsym),Counter(c>0 for e,c in Qsym.items() if 18-e[0]-e[3]-e[7]==14))
print('biggest leading rep',min(lead.items(),key=lambda r:r[1]))

from math import prod,factorial
@lru_cache(None)
def Bint(a,b):
 a,b=F(a),F(b);assert a.denominator==1 and a>0 and b>0
 return F(factorial(int(a)-1))/prod(b+i for i in range(int(a)))
def Bhalf(a,b):
 a,b=F(a),F(b);assert min(a,b)>0 and a.denominator==b.denominator==2
 def gp(a):
  n=int(a-F(1,2));return F(factorial(2*n),4**n*factorial(n))
 return gp(a)*gp(b)/factorial(int(a+b)-1)
@lru_cache(None)
def I(j):
 if j==1:return F(0),F(1,4)
 if j<=0:return sum(F(comb(-j,k),2*k+1) for k in range(-j+1)),F(0)
 a,b=I(j-1);r=F(2*j-3,2*j-2)
 return F(1,(2*j-2)*2**(j-1))+r*a,r*b
@lru_cache(None)
def uterm(a,b):
 a,b=F(a),F(b)
 assert a.denominator==b.denominator==2 and a>=F(-1,2)
 n=int(a+F(1,2));j0=int(a+b+2);r=F(2)**int(a+b+2)
 u=v=F()
 for i in range(n+1):
  q,p=I(j0-i);f=(-1)**(n-i)*comb(n,i)*r
  u+=f*q;v+=f*p
 return u,v
@lru_cache(None)
def tri_pi(A,Z,U,B,C,V):
 out=[F(),F()]
 for i in range(B+1):
  for j in range(C+1):
   a,b=uterm(F(A+Z+i+j+1)-U,-V)
   c=(-1)**(i+j)*comb(B,i)*comb(C,j)*Bint(A+i+1,Z+j+1)
   out[0]+=c*a;out[1]+=c*b
 return tuple(out)

@lru_cache(None)
def J(n):
 if n==1:return F(0),F(1)
 if n<=0:return sum(F(comb(-n,j)*2**(-n-j)*(-1)**j,2*j+1) for j in range(-n+1)),F(0)
 a,b=J(n-1);f=F(2*n-3,4*n-4)
 return F(1,4*n-4)+f*a,f*b
@lru_cache(None)
def bright_layer_moment(A,B):
 # integer A>=0, B half integer, substitution w=2-u.
 assert F(A).denominator==1 and min(A,0)==0 and F(B).denominator==2
 d=h=F()
 for j in range(int(A)+1):
  k=B+j+1;scale=F((-1)**j*comb(int(A),j)*2**(int(A)-j))/k
  d-=scale;h+=scale*F(2)**(k.numerator//k.denominator)
 return d,h
@lru_cache(None)
def dark_layer_moment(A,B):
 # half-integer A>=-.5, integer B, substitution u=s^2.
 a,b=F(A),F(B)
 assert a.denominator==2 and b.denominator==1 and a>=F(-1,2)
 n=int(a+F(1,2));d=h=F()
 for j in range(n+1):
  x,y=J(-int(b)-j);f=2*(-1)**j*comb(n,j)*2**(n-j)
  d+=f*x;h+=f*y
 return d,h
@lru_cache(None)
def tri_layer(A,Z,U,B,C,V):
 # x^A z^Z in the bright triangle: two half-integer powers, complement integer.
 d=h=F()
 for i in range(B+1):
  for j in range(C+1):
   a,b=bright_layer_moment(A+Z+i+j+1-U,-V)
   f=(-1)**(i+j)*comb(B,i)*comb(C,j)*beta(A+i+1,Z+j+1)
   # Half-integer beta = exact rational * pi, not its directed estimate.
   def gr(x):
    m=int(x-F(1,2));return F(factorial(2*m),4**m*factorial(m))
   n=A+Z+i+j+2
   f=(-1)**(i+j)*comb(B,i)*comb(C,j)*gr(A+i+1)*gr(Z+j+1)/factorial(int(n)-1)
   d+=f*a;h+=f*b
 upper0=directed(d,h,S2,True)*PI[1]
 # On the dark triangle use sqrt(xz) <= (x+z)/2 and complement x,z.
 d=h=F()
 ap=int(A-F(1,2));zp=int(Z-F(1,2))
 for i in range(ap+1):
  for j in range(zp+1):
   a,b=dark_layer_moment(B+C+i+j+1-V,1-U)
   f=F((-1)**(i+j)*comb(ap,i)*comb(zp,j),2)*Bint(B+i+1,C+j+1)
   d+=f*a;h+=f*b
 return upper0+directed(d,h,HH,True)
@lru_cache(None)
def bulk_exact(A,Z,U,B,C,V,up):
 a,b=tri_pi(A,Z,U,B,C,V);c,d=tri_pi(B,C,V,A,Z,U)
 return directed(a+c,b+d,PI,up)
qmax=hi/(hi+1)
def posxz(u,v,bl):
 mx,my,mz=u;nx,ny,nz=v
 A,Y,Z=(5-t for t in u);B,W,C=(5-t for t in v)
 U=F(21,2)-sum(u);V=F(21,2)-sum(v)
 if bl:
  X=F(mz)+F(1,2);Z0=F(mx)+F(1,2);U0=6-my
  xz=tri_layer(X,Z0,U0,B,C,V)
  return pw(hi,X+B,True)*xz*pw(R,U0+abs(V),True)
 return hi**(A+B)*bulk_exact(A,Z,U,B,C,V,True)*pw(R,abs(U)+abs(V),True)
@lru_cache(None)
def positive_half(u,v,k,l):
 mx,my,mz=u;nx,ny,nz=v
 A,Y,Z=(5-t for t in u);B,W,C=(5-t for t in v)
 U=F(21,2)-sum(u);V=F(21,2)-sum(v)
 qfac=pw(1+qmax/b0,max(0,-V),True)
 companion=pw(F(2),max(0,V-W),True)
 if mx+mz<=4:
  q=beta(Y+1,U-Y-1)
  xz=posxz(u,v,True)
 else:
  qfac*=pw(1+qmax/b0,max(0,-U),True)
  q=pw(F(1,2),Y+1-max(U,0),True)/(Y+1-max(U,0))
  xz=posxz(u,v,False)
 return xz*q*qfac*companion*ang(k,l,True)

def tile_power(u,v,k):
 if u[0]+u[2]<=4:return F(23,2)-k-sum(u)-v[1]
 return 7-k-u[1]-v[1]
@lru_cache(None)
def positive_total(u,v,k,l):
 if min(u[0]+u[2],v[0]+v[2])>=5:
  U=F(21,2)-sum(u);V=F(21,2)-sum(v)
  y=beta(F(6-u[1])-max(U,0),F(6-v[1])-max(V,0))
  h=pw(1+qmax/b0,max(0,-U)+max(0,-V),True)
  return posxz(u,v,False)*y*h*ang(k,l,True)*pw(b0,tile_power(u,v,k)-2,True)
 return positive_half(u,v,k,l)*pw(b0,tile_power(u,v,k)-2,True)+positive_half(v,u,k,l)*pw(b0,tile_power(v,u,k)-2,True)
@lru_cache(None)
def y_beta_lower(a,b):
 a,b=F(a),F(b);m=(a.numerator+a.denominator-1)//a.denominator;n=(b.numerator+b.denominator-1)//b.denominator
 assert min(m,n)>=0
 s,t=Y0,1-Y0
 return 2*sum((-1)**j*comb(n,j)*(t**(m+j+1)-s**(m+j+1))/(m+j+1) for j in range(n+1))

def run(bmin,cut):
 global b0,Y0
 b0=F(bmin);Y0=F(cut)
 for cache in [y_beta_lower,positive_half,positive_total]:cache.cache_clear()
 UP=F()
 for e,c in Qsym.items():
  if c<=0:continue
  u,v=pol(e);k,l=e[3],e[5]
  UP+=c*positive_total(u,v,k,l)
 LOW=F()
 for e,c in lead.items():
  u,v=pol(e);k,l=e[3],e[5]
  A,Y,Z=(5-t for t in u);B,W,C=(5-t for t in v)
  U=F(21,2)-sum(u);V=F(21,2)-sum(v)
  dy=y_beta_lower(Y-U,W-V)
  xz=bulk_exact(A,Z,U,B,C,V,False)
  cs=lo**(A+B)*ang(k,l,False)*pw(1+qmax/(b0*Y0),-max(U,0)-max(V,0),False)*pw(R,-abs(U)-abs(V),False)
  LOW+=(-c)*xz*dy*cs
 assert UP>0 and LOW>0
 threshold=max(int(b0),UP.numerator*LOW.denominator//(UP.denominator*LOW.numerator)+1)
 assert threshold*LOW>UP
 return threshold,UP,LOW
b,U,L=run(10,F(1,8))
assert b==12 and 12*L>U
print('exact sharpened whole-split exterior belt b≥12; U<.03:',U<F(3,100),'LOW>',L>F(13,5000),flush=True)
