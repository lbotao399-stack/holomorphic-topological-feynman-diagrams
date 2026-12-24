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
y,z=S.symbols('y z')
a=y/2;b=y+S.Rational(1,2);c=2-3*y/2;d=S.Rational(3,2)-y
cen=(c/d-a/b)/2;r=(c/d+a/b)/2
res=[];rels=[]
for j in range(2):
 cs=defaultdict(int)
 for (i,k,l),v in K.items():cs[k,l]+=v[j]
 # Extract high z coefficients first. No derivative or denominator from low z powers matters.
 cc=[S.Poly(0,y) for _ in range(D[2]+1)]
 for (k,l),v in cs.items():
  if not v:continue
  coef=S.Poly(y**k*(1-y)**(D[1]-k),y)*S.Rational(v,2**D[0]*L)
  for r0 in range(max(12,l),D[2]+1):
   cc[r0]+=coef*((-1)**(r0-l)*comb(D[2]-l,r0-l))
 rr=S.Integer(0)
 for m,w in [(12,S.Integer(1)),(14,S.Rational(13,2)),(16,S.Rational(195,8))]:
  rr+=w*r**(m-12)*sum(cc[k].as_expr()*comb(k,m)*cen**(k-m) for k in range(m,D[2]+1))
 R=S.factor(S.cancel(rr/(b*d)**6))
 print('angle coefficient',j,'degrees',*[S.degree(x,y) for x in S.fraction(R)],'nonzero',bool(R),flush=True)
 # coefficient of y^-1 in R/√(-b*d), proxy for residue over infinity up to +/- i.
 t=S.Symbol('t')
 f=S.cancel(R.subs(y,1/t))/S.sqrt(-b.subs(y,1/t)*d.subs(y,1/t)*t*t)
 n=max(0,S.degree(S.fraction(R)[0],y)-S.degree(S.fraction(R)[1],y))
 P0=S.series(f,t,0,1).removeO().expand().coeff(t,0)
 print('exact infinity residue coefficient, up to i phase',P0,flush=True)
 res.append(P0);rels.append(R)

assert res==[S.Rational(1881381888,5005),-S.Rational(282835136,4095)]
for R in rels:
 den=S.Poly(S.fraction(R)[1],y)
 B0=S.Poly((b*d)**30,y)
 assert B0.rem(den).is_zero
r0=S.cancel((c/d+a/b)/2)
H=1+2*y-2*y**2
assert S.cancel(2*b*d*r0-H)==0
for Q in [b,d,a*c,(a+b)*(c-d)]:
 assert S.gcd(H,S.together(Q))==1
# Three square classes are independent: all their two-element root sets are disjoint.
V0=[S.Poly(x,y) for x in [b*d,a*c,(a+b)*(c-d)]]
assert all(V.degree()==2 and S.gcd(V,V.diff()).degree()==0 for V in V0)
assert all(S.gcd(V0[i],V0[j]).degree()==0 for i in range(3) for j in range(i))
from fractions import Fraction as F
def at(inv,n):
 a=sum(F((-1)**k,(2*k+1)*inv**(2*k+1)) for k in range(n))
 b=a+F((-1)**n,(2*n+1)*inv**(2*n+1))
 return min(a,b),max(a,b)
a0,a1=at(5,25);b0,b1=at(239,12)
pi=(16*a0-4*b1,16*a1-4*b0)
r30=F(10**20,173205080756887729353);r31=F(10**20,173205080756887729352)
assert r30**2<F(1,3)<r31**2
lo=F(1881381888,5005)*r30-F(282835136,4095)*pi[1]
hi=F(1881381888,5005)*r31-F(282835136,4095)*pi[0]
assert 41<lo<hi<42
print('rational residue data: angular-log coefficient finite residue zero at H, nonzero residues at both infinite sheets',flush=True)

P=S.expand(b*d);J=8
u=S.symbols('h0:18')
h=sum(v*y**k for k,v in enumerate(u))
for R,rho in zip(rels,res):
 F0=S.cancel((R-rho)*P**J)
 S.Poly(F0,y,domain=S.QQ)
 E=S.Poly(P*S.diff(h,y)+(S.Rational(1,2)-J)*S.diff(P,y)*h-F0,y)
 sol=S.solve(E.all_coeffs(),u,dict=True)
 assert len(sol)==1 and len(sol[0])==len(u)
 h0=S.factor(h.subs(sol[0]));Q0=S.cancel(h0/P**J)
 assert S.cancel(P*S.diff(Q0,y)+S.diff(P,y)*Q0/2-(R-rho))==0
 assert S.cancel(Q0.subs(y,1-y)+Q0)==0
 assert S.cancel(R.subs(y,1-y)-R)==0
 print('exact algebraic primitive numerator',h0,flush=True)
assert S.cancel(a.subs(y,1-y)-(c-d))==0 and S.cancel(b.subs(y,1-y)-d)==0
assert S.cancel((a+b).subs(y,1-y)-c)==0 and S.cancel((c-d).subs(y,1-y)-a)==0
# The endpoint-0 curve is the biquadratic cover defined by Y^2=P and Z0^2=a*c.
branch=[-S.Rational(1,2),S.Rational(0),S.Rational(4,3),S.Rational(3,2)]
assert S.Poly(P*a*c,y).sqf_part().degree()==4
l=(branch[0]-branch[2])*(branch[1]-branch[3])/((branch[0]-branch[3])*(branch[1]-branch[2]))
assert l==S.Rational(33,32)
print('two elliptic endpoint masters reduce by reflection to one: 2*log(g)*d atan(w0), with nonzero residue multiplier',flush=True)
