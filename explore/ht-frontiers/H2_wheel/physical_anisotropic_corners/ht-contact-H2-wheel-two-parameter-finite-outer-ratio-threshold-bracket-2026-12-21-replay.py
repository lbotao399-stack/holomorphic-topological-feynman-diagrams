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
a0=set();p0=set()
for key,c in Rows.items():
 if not c:continue
 for t,z in UE[key[6]]:
  e=tuple(key[i]+t[i] for i in range(3));a0.add(e)
  if c>0:p0.add(e)
order=sorted(a0,key=lambda x:(sum(x),x))
mi=[]
for e in order:
 if not any(all(i>=j for i,j in zip(e,w)) for w in mi):mi.append(e)
Q=defaultdict(int)
for key,c in Rows.items():
 if not c:continue
 for t,z in UE[key[6]]:
  e=tuple(key[i]+t[i] for i in range(3))
  if e not in mi:continue
  for p,v in VE[key[7]]:
   f=tuple(key[i]+p[i] for i in range(3,6))
   Q[e, key[8:],f]+=c*z*v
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

assert {e for e in a0 if sum(e)==9} == {(2,3,4),(2,4,3),(3,2,4),(4,2,3)}
assert all(sum(e)>=9 and min(e[i]+e[j] for i,j in ((0,1),(0,2),(1,2)))>=5 for e in a0)
assert all(c<0 for (e,kl,f),c in Q.items() if sum(e)==9 and c)
assert all(any(ee==e and c for (ee,kl,f),c in Q.items()) for e in a0 if sum(e)==9)
E=[(0,5,6),(0,6,5),(5,0,6),(6,0,5)]
grid=[F(1,100),F(1,10),F(1,4),F(1,2),F(1),F(2),F(4),F(10),F(100)]
npos=Counter()
def val(A,B,e):
 r=[F(),F()]
 T=A+B+A*B
 for (ee,kl,(i,j,k)),c in Q.items():
  if ee!=e or not c:continue
  ms=ch(*kl,A,B);f=c*A**i*B**j
  for l in (0,1):r[l]+=f*ms[l]
 return r


from math import isqrt
from heapq import heappop,heappush
from itertools import count
A=F(100);B=F(1);T=A+B+A*B
cc={k:ch(*k,A,B) for k in set(key[8:] for key in Rows)}
alpha0=sum((-1)**j/T**j/F(2*j+1) for j in range(28));alpha1=alpha0+T**(-28)/57
Rr,r,s=__import__('sympy.polys.rings',fromlist=['ring']).ring('r,s',__import__('sympy.polys.domains',fromlist=['QQ']).QQ)
V0=A*(1-r*r)+A*(1-s*s)+(1-r*r)*(1-s*s)
@lru_cache(None)
def mon(i,j,k,p,v):
 return r**(2*i)*s**(2*j)*(1-r*r)**k*(1-s*s)**p*V0**v
P=[Rr.zero,Rr.zero]
for key,c in Rows.items():
 if c==0 or key[0]!=0:continue
 i,j,k,l=key[1],key[2],key[4],key[5];u,v=key[6],key[7]
 p_y=i+u-5;p_z=j+u-5
 assert min(p_y,p_z)>=0 and k+l+v>=5
 z=c*A**key[3]
 g=mon(p_y,p_z,k,l,v)
 for e,cc0 in enumerate(cc[key[8:]]):P[e]+=z*cc0*g
D=[max(p.degree(r) for p in P),max(p.degree(s) for p in P)]
del r,s
def bern(v):
 m={k:F(int(c.numerator),int(c.denominator)) for k,c in v.items()}
 return {(i,j):sum(c*F(comb(i,k),comb(D[0],k))*F(comb(j,l),comb(D[1],l)) for (k,l),c in m.items() if k<=i and l<=j)
              for i in range(D[0]+1) for j in range(D[1]+1)}
N0,N1=map(bern,P)
NegU={i:-N0[i]+max(-alpha0*N1[i],-alpha1*N1[i]) for i in N0}
PosU={i:N0[i]+max(alpha0*N1[i],alpha1*N1[i]) for i in N0}
print('face degrees',D,Counter(v>0 for v in NegU.values()),flush=True)
def bipow(x,up):
 assert x>0
 K=2**100; q=isqrt(x.numerator*K*K//x.denominator)
 return F(K,q if up else q+1)/x**5
@lru_cache(None)
def bw(a,b):
 q=1/a
 for k in range(1,b):q*=k/(a+k)
 return q
def V(P):
 x,y=(1-p*p for p in P);return A*(x+y)+x*y
Scl=2**250
mup=lambda x:-((-x.numerator*Scl)//x.denominator)
Nprod=prod(d+1 for d in D)
corners=list(product((0,1),repeat=2))
def evalbox(B,lo,hi,parts,Q0):
 vol=prod(b-a for a,b in zip(lo,hi));fac=Q0*2**sum(a*b for a,b in zip(D,parts))
 P=[V(X) for X in product(*zip(lo,hi))]
 W=F();neg=F()
 if min(P)==0:
  assert hi==[F(1)]*2 and hi[0]-lo[0]==hi[1]-lo[1]
  K=bipow(A*(1-lo[0]),True)
  for k,c in B.items():
   if c<=0:continue
   a,b=D[0]-k[0],D[1]-k[1]
   n=F(a+b+2)-F(11,2);assert n>0
   W+=c*comb(D[0],k[0])*comb(D[1],k[1])*(bw(n,k[0]+1)/(b+1)+bw(n,k[1]+1)/(a+1))*K
 else:
  csum=[0]*4
  for k,c in B.items():
   if c<=0:continue
   for j,t in enumerate(corners):csum[j]+=c*prod(k[i]+1 if v else D[i]+1-k[i] for i,v in enumerate(t))
  W=sum(c*bipow(v,True) for c,v in zip(csum,P))/(Nprod*prod(d+2 for d in D))
 den=sum(c for c in B.values() if c<0)
 if den:
  d=[hi[i]-lo[i] for i in range(2)]
  vr=F()
  for k,c in B.items():
   if c>=0:continue
   z=[1-lo[i]**2-2*lo[i]*d[i]*F(k[i]+1,D[i]+2)-d[i]**2*F((k[i]+1)*(k[i]+2),(D[i]+2)*(D[i]+3)) for i in range(2)]
   vr+=c*(A*sum(z)+z[0]*z[1])
  neg=F(den,Nprod)*bipow(vr/den,False)
 return mup((W+neg)*vol/fac)
def split(B,axis):
 H={};K={};d=D[axis]
 for p in range(D[1-axis]+1):
  rg=lambda i:(i,p) if axis==0 else (p,i)
  L=[B[rg(i)] for i in range(d+1)]
  for j in range(d+1):
   H[rg(j)]=L[0]<<(d-j);K[rg(d-j)]=L[-1]<<(d-j)
   L=[x+y for x,y in zip(L,L[1:])]
 return H,K
def mass(P,cap,stop):
 Q0=lcm(*(c.denominator for c in P.values()));Q={k:int(c*Q0) for k,c in P.items()}
 L=[];seq=count();tot=0;volume=F()
 def add(B,l,h,d):
  nonlocal tot,volume
  v=evalbox(B,l,h,d,Q0);tot+=v;volume+=prod(y-x for x,y in zip(l,h))
  if v>0 or max(d)<4:heappush(L,(-v,next(seq),B,l,h,d))
 def cut(B,l,h,d,j):
  ll=l.copy();hh=h.copy();ll[j]=hh[j]=(h[j]+l[j])/2
  x,y=split(B,j);dd=d.copy();dd[j]+=1
  return [(x,l,hh,dd),(y,ll,h,dd)]
 add(Q,[F(0)]*2,[F(1)]*2,[0,0])
 for i in range(cap):
  assert volume==1
  if F(tot,Scl)<stop:break
  if not L:break
  w,_,B,l,h,d=heappop(L);tot+=w;volume-=prod(y-x for x,y in zip(l,h))
  if h==[F(1)]*2:
   assert d[0]==d[1]
   for z in cut(B,l,h,d,0):
    for z0 in cut(*z,1):add(*z0)
  else:
   j=max(range(2),key=lambda i:(h[i]-l[i])/max(F(1,32),min(l[i],1-h[i])))
   for z in cut(B,l,h,d,j):add(*z)
  if i%40==0:print('face progress',i,float(F(tot,Scl)),flush=True)
 assert volume==1
 return F(tot,Scl),i

neg,i=mass(NegU,600,F(0));pos,j=mass(PosU,600,F(4*10**11))
assert neg < -15*10**10 and pos < 4*10**11
assert F(4*4*10**11,14*14*202**3)<1000
from math import factorial
def gm(x):
 assert x>0 and x.denominator in (1,2)
 if x.denominator==1:return F(factorial(int(x)-1)),0
 n=int(x-F(1,2));return F(factorial(2*n),4**n*factorial(n)),1
def beta(x,y):
 a,e=gm(F(x));b,f=gm(F(y));c,g=gm(F(x)+F(y));return a*b/c,e+f-g
P=R=F()
for (e,kl,(i,j,k)),c in Q.items():
 if sum(e)!=9 or not c:continue
 x,y,z=e
 d,ed=beta(z+1,F(9,2)-z)
 f,ef=beta(y+z-F(7,2),F(9,2)-y)
 assert ed+ef==2
 p,q=cc[kl];P+=c*A**i*B**j*d*f*p;R+=c*A**i*B**j*d*f*q
U=max(P+R*alpha0,P+R*alpha1)
L=min(P+R*alpha0,P+R*alpha1)
# Outer denominator is sqrt(T)*(BC)^(7/2); corner adds b*T^(11/2).
base=B*T**6*F(202)**3
assert 3*U/(15*base) < -1000000
assert 4*L/(14*base) > -2000000
print('strictly 0<naive boundary face<1000 and -2000000<omitted corner<-1000000; exact source')
L,U=defaultdict(F),defaultdict(F)
base=B*T**6*F(202)**3
for (e,kl,(i,j,k)),c in Q.items():
 if sum(e)!=9 or not c:continue
 p,q=cc[kl]
 x=-c*A**i*B**j
 L[e]+=x*min(p+q*alpha0,p+q*alpha1)/(15*base)
 U[e]+=x*max(p+q*alpha0,p+q*alpha1)/(14*base)

assert F(4*15*10**10,15*15*202**3)>320
assert L[2,3,4]>6000000 and L[2,4,3]>1500000 and L[3,2,4]>8800000
assert U[2,3,4]<6500000 and U[2,4,3]<1710000 and U[3,2,4]<9600000 and U[4,2,3]<70000
# For r>=100, bound each explicit positive rational density between c/r^2.
Z=F(10000)
for a,b,lo,hi in [(64,36,F(1,5),F(205,1000)),(32,20,F(1,10),F(102,1000))]:
 assert F(a,315)/(1+4/Z)**5 > lo
 assert F(a,315)*(1+b/Z+ (192/Z**2 if a==32 else 0))<hi
assert F(32,315)*(1/Z+24/Z**2+336/Z**3)<F(2,100000)
# Supposed probe support [1/3,2/3], all 0/1 smooth transition 1..2.
# lower ratio: integrate positive lower tail above sqrt(2*9e7/(100/3))<2330
assert 2330**2 > F(2*9*10**7)/(F(100,3))
assert (7500000*F(1,5)+8800000*F(1,10))/2330>1000
# upper ratio: upper sharp tail starting at sqrt(5e9/(200/3))>8600
assert 8600**2 < F(5*10**9)/F(200,3)
assert (8210000*F(205,1000)+9600000*F(102,1000)+70000*F(2,100000))/8600 <320
print("strict physical ratio bracket (90000000,5000000000) for all allowed probes")
