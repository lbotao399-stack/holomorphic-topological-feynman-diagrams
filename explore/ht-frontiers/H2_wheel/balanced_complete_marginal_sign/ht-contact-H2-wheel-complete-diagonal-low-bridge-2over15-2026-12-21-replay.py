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
# Fix a=1, choose r=b/(1+b) and angular q=(1-r)/2.
from sympy.polys.domains import QQ
rr,B=ring('B',QQ);TT=B**2+2*B;BB=1+B;CC=1+B
@lru_cache(None)
def ipow(j):
 if j==1:return (),F(1)
 if j<=0:return tuple((F(comb(-j,h),2*h+1),-h,0) for h in range(-j+1)),F(0)
 a,b=ipow(j-1);r=j-1;c=F(2*j-3,2*j-2)
 return ((F(1,2*r),r,-r),*((c*x,i,m) for x,i,m in a)),c*b
@lru_cache(None)
def TC(k,l):
 al=F(3,2)+k;be=1/al
 for h in range(1,6-k):be*=h/(al+h)
 m,n=k+1,l+1
 a=b=rr.zero
 for h in range(7-n):
  z0=2*be*comb(6-n,h)*(-1)**h
  for j in range(n+h+1):
   u,v=ipow(7-m-j);c=z0*comb(n+h,j)*(-1)**(n+h-j);q=k+l+h
   for x,i,m0 in u:a+=c*x*TT**(q+i)*BB**(l-k+5+m0)*CC**(5+m0)
   if v:b+=c*v*TT**q*BB**(l-k+5)*CC**5
 return a,b
CA={ (e[3],e[5]):TC(e[3],e[5]) for e in Qsym}
L0=lcm(*(int(c.denominator) for ps in CA.values() for p in ps for c in p.values()))
CA={k:tuple({j[0]:int(c*L0) for j,c in p.items()} for p in ps) for k,ps in CA.items()}
from sympy.polys.rings import ring
from sympy.polys.domains import ZZ
from collections import defaultdict,Counter
rrs,u1,u2,u3,v1,v2,v3=ring('u1,u2,u3,v1,v2,v3',ZZ)
U=u1*u2+u1*u3+u2*u3;V=v1*v2+v1*v3+v2*v3
G=defaultdict(dict)
for e,c in Qsym.items():
 M,N=(e[1],e[0],e[4]),(e[2],e[7],e[6])
 k,l=e[3],e[5];m,n=sum(M),sum(N)
 assert m+n+k+l==18 and m>=4 and n>=4
 y=tuple(5-j for j in (*M,*N))
 q=G[k,l,m,n];q[y]=q.get(y,0)+c
G={k:rrs.from_dict({p:c for p,c in v.items() if c}) for k,v in G.items()}
groups=sorted({(k,l) for k,l,m,n in G})
zero=rrs.zero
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

K={}
for (i,j,k,l,m,n,p,q,r,s),c in Rows.items():
 if not c:continue
 for t,x in UE[p]:
  for z,y in VE[q]:
   v=(i+t[0],l+z[3],j+t[1],m+z[4],k+t[2],n+z[5],r,s)
   K[v]=K.get(v,0)+c*x*y
K={k:c for k,c in K.items() if c}
D=[max(k[j]+k[j+1] for k in K) for j in (0,2,4)]
Db=max(sum(k[:4])+max(max(p,default=0) for p in CA[k[6:]]) for k in K)
Bnd=sum(abs(c)*max(sum(map(abs,p.values())) for p in CA[k[6:]])*2**(sum(D)-sum(k[:6])) for k,c in K.items())
bits=Bnd.bit_length()+2;base=2**bits;mask=base-1
assert 2*Bnd<base
AA={k:tuple(sum(c*base**j for j,c in p.items()) for p in v) for k,v in CA.items()}
PK={}
for k,c in K.items():
 q,r=PK.get(k[:6],(0,0));a,b=AA[k[6:]]
 f=c*base**sum(k[:4]);PK[k[:6]]=q+a*f,r+b*f
for d in D:
 new={}
 for k,(a,b) in PK.items():
  for j in range(d-k[0]-k[1]+1):
   key=(*k[2:],k[0]+j);x,y=new.get(key,(0,0));c=comb(d-k[0]-k[1],j)
   new[key]=x+c*a,y+c*b
 PK=new
def decode(x):
 p=[0]*(Db+1);j=0
 while x:
  z=x&mask
  if z>=base//2:z-=base
  assert abs(z)<=Bnd
  p[j]=z;j+=1;x=(x-z)>>bits
 return p

from math import factorial
rn,w=ring('w',QQ)
Dphi=4-w*w
Pows=[Dphi**j for j in range(Db+2)]
A0=[{e[0]:int(c) for e,c in (2**j*w**(2*j)*Pows[Db-j+1]).items()} for j in range(Db+1)]
C0=[{e[0]:int(c) for e,c in (2**(j+1)*w**(2*j+1)*Pows[Db-j]).items()} for j in range(Db+1)]
def pack(p,out):
 r=[0]*(2*Db+3)
 for j,c in enumerate(p):
  if not c:continue
  for k,m in out[j].items():r[k]+=c*m
 return r
PK={ix:(pack(decode(a),A0),pack(decode(b),C0)) for ix,(a,b) in PK.items()}
small=min(next(i for i,c in enumerate(p) if c) for v in PK.values() for p in v if any(p))
large=max(max(i for i,c in enumerate(p) if c) for v in PK.values() for p in v if any(p))
print("low diagonal exact global shape factor",small,large,flush=True)
M0=22
def at(x,n):
 a=sum((-1)**j*x**(2*j+1)/F(2*j+1) for j in range(n));b=a+(-1)**n*x**(2*n+1)/F(2*n+1);return min(a,b),max(a,b)
lo,hi=at(F(1,5),40);l,h=at(F(1,239),20)
pl,ph=16*lo-4*h,16*hi-4*l
p0,pd=(pl+ph)/2,(ph-pl)/2
L=lcm(p0.denominator,pd.denominator,*(2**(2*j-1)*(2*j+1) for j in range(1,M0)),2**(2*M0-1)*(2*M0+1))
coef=[(0,int(p0*L))]+[(2*j+1,int((-1)**(j+1)*4*L/F(2**(2*j+1)*(2*j+1)))) for j in range(M0)]
err=[(0,int(pd*L)),(2*M0+1,int(4*L/F(2**(2*M0+1)*(2*M0+1))))]
E=large-small+2*M0+1
BC=[comb(E,j) for j in range(E+1)]
Q0=L0*L*lcm(*BC)*prod(lcm(*(comb(d,j) for j in range(d+1))) for d in D)
den=L0*L
SM=[]
for ix,(A,C) in PK.items():
 o=[0]*(E+1);t=o.copy()
 for k in range(small,large+1):
  a,c=A[k],C[k]
  if a:o[k-small]+=a*L
  if c:
   for j,f in coef:o[k-small+j]+=c*f
   for j,f in err:t[k-small+j]+=c*f
 div0=prod(comb(d,j) for d,j in zip(D,ix))*den
 po=[(Q0//(div0*BC[j]))*n for j,n in enumerate(o)]
 pe=[(Q0//(div0*BC[j]))*n for j,n in enumerate(t)]
 assert all(Q0%(div0*v)==0 for v in BC)
 b=[]
 for j in range(E+1):
  a=sum(po[k]*comb(j,k) for k in range(j+1));c=sum(pe[k]*comb(j,k) for k in range(j+1))
  b.append(a+abs(c))
 SM.append((ix,b))
SC=SM
print("low diagonal transformed shape degrees",D,E,len(SC),flush=True)
# Split routines keep exact powers of 2 separately.
def split1(z):
 d=len(z)-1;L=[0]*(d+1);R=[0]*(d+1)
 for k in range(d+1):
  L[k]=z[0]<<(d-k);R[d-k]=z[-1]<<(d-k)
  z=[a+b for a,b in zip(z,z[1:])]
 return L,R
def ssplit(B):
 A=[];C=[]
 for e,v in B:
  l,r=split1(v);A.append((e,l));C.append((e,r))
 return A,C
def bsplit(B,axis):
 L={};R={};d=D[axis]
 for ij in product(*(range(D[j]+1) for j in range(3) if j!=axis)):
  def key(i):return tuple(list(ij[:axis])+[i]+list(ij[axis:]))
  v=[B.get(key(j),0) for j in range(d+1)]
  a,b=split1(v)
  for i in range(d+1):L[key(i)]=a[i];R[key(i)]=b[i]
 return L,R

from collections import Counter
assert D[0]==D[1]
XJ=dict(SC); Q0*=4
Z0=[0]*(E+1)
def orb(k):
 p=(k[1],k[0],k[2])
 return (k,p,tuple(d-j for d,j in zip(D,k)),tuple(d-j for d,j in zip(D,p)))
keys={w for k in XJ for w in orb(k)}
SC=[(k,list(map(sum,zip(*(XJ.get(w,Z0) for w in orb(k)))))) for k in sorted(keys)]
print('diagonal pair and complement symmetry averaged',D,len(SC),flush=True)
from heapq import heappush,heappop
from itertools import count
INT=1<<360
def iup(m):return -((-m.numerator*INT)//m.denominator)
@lru_cache(None)
def wt(x,up):
 assert x>0
 K=1<<100;n=isqrt(x.numerator*K*K//x.denominator)
 return F(K,n if up else n+1)/x**5
@lru_cache(None)
def Beta(H,J):
 v=1/H
 for j in range(1,J):v*=j/(H+j)
 return v
FPROD=prod(d+1 for d in D)
corners=list(product((0,1),repeat=3))
NPROD=prod(d+2 for d in D)
def Scoef(X):
 x,y,z=X
 return 4*z*(x+y),2*x*y-z*(x+y)
def Dcoef(X):
 a,b=Scoef(X);c,d=Scoef([1-t for t in X])
 return a*c,a*d+b*c,b*d
def extrem(c,lo,hi,minimum):
 lo,hi=lo*lo,hi*hi
 a,b,d=c;v=[a+b*t+d*t*t for t in (lo,hi)]
 if d:
  t=-b/(2*d)
  if lo<t<hi:v.append(a+b*t+d*t*t)
 return min(v) if minimum else max(v)
def singular(B,lo,hi,parts,rg):
 dark=sum(t==1 for t in hi)>=2
 G=[1-v for v in hi] if dark else lo
 H=[1-v for v in lo] if dark else hi
 delta=hi[0]-lo[0]
 assert all(hi[i]-lo[i]==delta for i in range(3))
 ids=[i for i,u in enumerate(G) if not u];assert len(ids) in (2,3)
 rp=rg
 comp=Scoef([1-h for h in H]);f=min(comp[0]+comp[1]*t*t for t in rp)
 minc=min(2*rp[0]**2,4-rp[1]**2)
 if len(ids)==3:
  factor=wt(f*delta**2*minc,True);V=F()
  for k,c in B.items():
   if c<=0:continue
   h=tuple(D[i]-k[i] if dark else k[i] for i in range(3))
   v=F()
   for a,b,d in permutations(range(3)):
    H0=F(sum(h)+3)-11;H1=F(h[b]+h[d]+2)-F(11,2)
    assert min(H0,H1)>0
    v+=Beta(H0,D[a]-h[a]+1)/(H1*(h[d]+1))
   V+=c*prod(comb(D[j],k[j]) for j in range(3))*v
  return V*factor
 i,j=ids;k=next(r for r in range(3) if r not in ids)
 # For a zero edge corner, only coefficients joining its nonzero split are needed.
 pair=tuple(sorted((i,k))),tuple(sorted((j,k)))
 def coeff(e):
  return 2*rp[0]**2 if e==(0,1) else 4-rp[1]**2
 factor=wt(f*delta*G[k]*min(map(coeff,pair)),True);V=F()
 for q,c in B.items():
  if c<=0:continue
  h=tuple(D[j]-q[j] if dark else q[j] for j in range(3))
  a,b=h[i]+1,h[j]+1;H0=F(a+b)-F(11,2)
  assert H0>0
  V+=c*comb(D[i],q[i])*comb(D[j],q[j])*(Beta(H0,D[i]-h[i]+1)/b+Beta(H0,D[j]-h[j]+1)/a)/(D[k]+1)
 return V*factor
def evalbox(B,lo,hi,parts,rg,nd):
 ar=prod(b-a for a,b in zip(lo,hi));scale=Q0*2**(sum(d*p for d,p in zip(D,parts))+nd*E)
 dp=[extrem(Dcoef(X),*rg,True) for X in product(*zip(lo,hi))]
 if min(dp)==0:
  upper=singular(B,lo,hi,parts,rg)
 else:
  w=[wt(d,True) for d in dp];aa=[0]*8
  for e,c in B.items():
   if c<=0:continue
   for j,k in enumerate(corners):
    aa[j]+=c*prod(e[i]+1 if k[i] else D[i]+1-e[i] for i in range(3))
  upper=sum(c*l for c,l in zip(aa,w))/(FPROD*NPROD)
 nn=sum(c for c in B.values() if c<0);lower=F()
 if nn:
  sizes=[(D[j]+2)<<parts[j] for j in range(3)]
  bases=[int(lo[j]*(1<<parts[j]))*(D[j]+2) for j in range(3)]
  dx,dy,dz=sizes;Ds=prod(sizes);cc=[0]*3
  for e,c in B.items():
   if c>=0:continue
   x,y,z=[bases[j]+e[j]+1 for j in range(3)]
   X,Y,Z=dx-x,dy-y,dz-z
   a=4*z*(x*dy+y*dx);b=2*x*y*dz-a//4
   j=4*Z*(X*dy+Y*dx);k=2*X*Y*dz-j//4
   cc[0]+=c*a*j;cc[1]+=c*(a*k+b*j);cc[2]+=c*b*k
  mean=extrem([F(a,nn*Ds**2) for a in cc],*rg,False)
  lower=F(nn,FPROD)*wt(mean,False)
 return iup((upper+lower)*ar/scale)
def rbox(B,rg,nd,cap):
 H=[];seq=count();tot=0;vol=F()
 P={k:max(w) for k,w in B}
 def add(q,l,h,k):
  nonlocal tot,vol
  vv=evalbox(q,l,h,k,rg,nd);tot+=vv;vol+=prod(b-a for a,b in zip(l,h))
  if vv>0 or max(k)<3:heappush(H,(-vv,next(seq),q,l,h,k))
 def cut(q,l,h,k,ax):
  lr=list(l);hl=list(h);lr[ax]=hl[ax]=(l[ax]+h[ax])/2
  a,b=bsplit(q,ax);ks=list(k);ks[ax]+=1
  return [(a,l,hl,ks),(b,lr,h,ks)]
 def oct(q,l,h,k):
  S=[(q,l,h,k)]
  for j in range(3):S=[w for t in S for w in cut(*t,j)]
  return S
 for z in oct(P,[F(0)]*3,[F(1)]*3,[0]*3):add(*z)
 for t in range(cap):
  assert vol==1
  if tot<0:return tot,t
  if not H:return tot,t
  vv,_,q,l,h,k=heappop(H)
  tot+=vv;vol-=prod(b-a for a,b in zip(l,h))
  if min(extrem(Dcoef(X),*rg,True) for X in product(*zip(l,h)))==0:
   Z=oct(q,l,h,k)
  else:
   def score(i):
    return (h[i]-l[i])/max(F(1,32),min(l[i],1-h[i]))
   Z=cut(q,l,h,k,max(range(3),key=score))
  for z in Z:add(*z)
 return tot,cap
def interval(j,n,cap):
 B=SC
 for bit in [(j>>r)&1 for r in range(n-1,-1,-1)]:B=ssplit(B)[bit]
 g=(F(j,2**n),F(j+1,2**n))
 z,i=rbox(B,g,n,cap)
 print('ray Bernstein band',j,n,'refinements',i,'upper renorm',float(F(z,INT)/(1-sum(g)/2)**(Db-13)),flush=True)
 return z,i






todo=[(j,5) for j in range(16,25)]
got=[]
while todo:
 j,n=todo.pop(0);v,ref=interval(j,n,80 if n<=5 else 100)
 if v>=0:
  assert n<9,(j,n)
  todo=[(2*j,n+1),(2*j+1,n+1)]+todo
 else:got.append((F(j,2**n),F(j+1,2**n),v,ref))
assert got[0][0]==F(1,2) and got[-1][1]==F(25,32)
assert all(a[1]==b[0] for a,b in zip(got,got[1:])) and all(r[2]<0 for r in got)
assert 2*got[0][0]**2/(4-got[0][0]**2)==F(2,15)
assert 2*got[-1][1]**2/(4-got[-1][1]**2)>F(1,3)
print("CONNECTED FULL DIAGONAL [2/15,1/3] NEGATIVE",len(got),sum(r[3] for r in got),flush=True)
print("EXACT LOW DIAGONAL LEDGER",[(r[0],r[1],r[3]) for r in got],flush=True)
