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
# Generic two independent triangle rates a=1+U,b=1+V; exact finite shape jets.
from sympy.polys.domains import QQ
rr,U,V=ring('U,V',QQ)
AA=1+U;BB=1+V;T=AA*BB+AA+BB;B=1+BB;C=1+AA
@lru_cache(None)
def ipow(j):
 if j==1:return (),F(1)
 if j<=0:return tuple((F(comb(-j,h),2*h+1),-h,0) for h in range(-j+1)),F(0)
 a,b=ipow(j-1);r=j-1;c=F(2*j-3,2*j-2)
 return ((F(1,2*r),r,-r),*((c*x,i,m) for x,i,m in a)),c*b
@lru_cache(None)
def tri(a,b,c):
 assert min(a,b,c)>=0
 return T**a*B**b*C**c
@lru_cache(None)
def Tchannel(k,l):
 al=F(3,2)+k;be=1/al
 for h in range(1,6-k):be*=h/(al+h)
 m,n=k+1,l+1
 a=b=rr.zero
 for h in range(7-n):
  z0=2*be*comb(6-n,h)*(-1)**h
  for m0 in range(n+h+1):
   u,v=ipow(7-m-m0);c=z0*comb(n+h,m0)*(-1)**(n+h-m0);q=k+l+h
   for x,i,j in u:a+=c*x*tri(q+i,l-k+5+j,5+j)
   if v:b+=c*v*tri(q,l-k+5,5)
 return a,b
const={ (e[3],e[5]):Tchannel(e[3],e[5]) for e in Qsym}
for k,(A,B0) in const.items():
 a,b=Cterm(*k)
 assert A.get((0,0),0)==128*a and B0.get((0,0),0)==768*b
assert len(const)==24
JET=12
def jet(P):return rr.from_dict({e:c for e,c in P.items() if sum(e)<=JET})
DT=T-3;F0=rr.zero;F1=rr(F(1,6));DTP=rr.one
for j in range(1,JET+1):
 DTP=jet(DT*DTP)
 aa,bb=I(j); a,b=I(j+1); c=F((-1)**(j-1),3**j)
 F0+=c*(aa-a)*DTP;F1+=c*(bb-b)*DTP
vc=lambda c:F(int(getattr(c,'numerator',c)),int(getattr(c,'denominator',1)))
for E in (U,V):
 td=T.diff(E)
 for j,P in enumerate((F0,F1)):
  O0=2*T*(1+T)*P.diff(E)-td*(1+T)*P
  if not j:O0+=td*T
  assert all(not c or sum(e)>=JET for e,c in O0.items())
print('two-shape exact balanced normalization and angular jet ODE',flush=True)
rho=F(1,4)
assert 2*rho+2*rho+rho**2< F(3,2)
radial_norm=lambda P:sum(abs(vc(c))*rho**sum(e) for e,c in P.items())
angular_abs={k:radial_norm(a)+2*radial_norm(b) for k,(a,b) in const.items()}
jets={k:(jet(a+b*F0),jet(b*F1)) for k,(a,b) in const.items()}
L=lcm(*(int(c.denominator) for v in jets.values() for P in v for c in P.values()))
allj=[(i,j) for i in range(JET+1) for j in range(JET+1-i)]
idxj={e:i for i,e in enumerate(allj)}
ug,vg=ring('U,V',ZZ)[1:];Rjet=ug.ring
seed={k:tuple(Rjet.from_dict({e:int(c*L) for e,c in P.items()}) for P in ps) for k,ps in jets.items()}
@lru_cache(None)
def js(n,m,k,l):
 if not (n or m): return seed[k,l]
 if n:aa=js(n-1,m,k,l);ax=ug
 else:aa=js(n,m-1,k,l);ax=vg
 return tuple(Rjet.from_dict({e:c for e,c in (P+P*ax).items() if sum(e)<=JET}) for P in aa)
rp,u,v,w=ring('u,v,w',ZZ);S0=u*v+u*w+v*w
@lru_cache(None)
def star(k):
 M=sum(k);v0=S0**(M-4)
 return [(tuple(e[i]+5-k[i] for i in range(3)),c) for e,c in v0.items()]
K={}
for e,c in Qsym.items():
 for t,x in star((e[1],e[0],e[4])):
  for z,y in star((e[2],e[7],e[6])):
   key=(t[0],z[0],t[1],z[1],t[2],z[2],e[3],e[5])
   K[key]=K.get(key,0)+c*x*y
K={k:v for k,v in K.items() if v}
D=[max(k[j]+k[j+1] for k in K) for j in (0,2,4)]
print('two-shape exact row count and split degrees',len(K),D,flush=True)
@lru_cache(None)
def ceilnorm(n,m,k,l):
 u=angular_abs[k,l]*L*(1+rho)**(n+m)
 return (u.numerator+u.denominator-1)//u.denominator
def normkey(k):return ceilnorm(k[0]+k[1],k[2]+k[3],*k[6:])
# A polynomial coefficient of total degree j has absolute value <= norm*rho^(-j).
jetnorm={k:max(radial_norm(P) for P in data) for k,data in seed.items()}
@lru_cache(None)
def jceil(n,m,k,l):
 u=jetnorm[k,l]*(1+rho)**(n+m)
 return (u.numerator+u.denominator-1)//u.denominator
Bnd=sum(abs(c)*jceil(k[0]+k[1],k[2]+k[3],*k[6:])*2**(sum(D)-sum(k[:6])) for k,c in K.items())*4**JET
bits=Bnd.bit_length()+2;base=2**bits; mask=base-1
assert 2*Bnd<base
powers=[base**j for j in range(len(allj))]
@lru_cache(None)
def packed(n,m,k,l):
 return tuple(sum(c*powers[idxj[e]] for e,c in P.items()) for P in js(n,m,k,l))
PK={}
for k,c in K.items():
 a,b=packed(k[0]+k[1],k[2]+k[3],*k[6:])
 x,y,z=PK.get(k[:6],(0,0,0));PK[k[:6]]=x+c*a,y+c*b,z+abs(c)*normkey(k)
for deg in D:
 new={}
 for k,(a,b,M) in PK.items():
  for j in range(deg-k[0]-k[1]+1):
   key=(*k[2:],k[0]+j)
   x,y,z=new.get(key,(0,0,0));f=comb(deg-k[0]-k[1],j)
   new[key]=x+f*a,y+f*b,z+f*M
 PK=new
 print('two-shape exact degree elevation',deg,len(PK),flush=True)
def decode(q):
 r={};j=0
 while q:
  t=q&mask
  if t>=base//2:t-=base
  if t:r[allj[j]]=t
  assert abs(t)<=Bnd
  q=(q-t)>>bits;j+=1
  assert j<=len(allj)
 return r
radius=F(1,320)
GMIN=(1-radius)**2;GMAX=(1+radius)**2
lo=(F(314159265358979323846,10**20),F(173205080756887729352,10**20))
hi=(F(314159265358979323847,10**20),F(173205080756887729353,10**20))
assert lo[1]**2<3<hi[1]**2
def _alt(inv,n):
 a=sum(F((-1)**k,(2*k+1)*inv**(2*k+1)) for k in range(n));b=a+F((-1)**n,(2*n+1)*inv**(2*n+1));return min(a,b),max(a,b)
a,b=_alt(5,30);c,d=_alt(239,15)
assert lo[0]<16*a-4*d<16*b-4*c<hi[0]
pi0=lo[0]*lo[1];pi1=hi[0]*hi[1]
def bounds(v):
 aa,bb,M=v;a=decode(aa);b=decode(bb)
 out=F(M)*(radius/rho)**(JET+1)
 for e in set(a)|set(b):
  v0,v1=a.get(e,0),b.get(e,0)
  x,y=sorted((v0+v1*pi0,v0+v1*pi1))
  out+=max(abs(x),abs(y))*radius**sum(e) if any(e) else y
 return out
BOUNDS={k:bounds(w) for k,w in PK.items()}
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
 Q=2**750;n=isqrt(a.numerator*Q**2//a.denominator)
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
 other=S([1-x for x in high],1-Xhi);f=wt(GMIN**2*other*δ*Xlo,True)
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
  assert GMIN*(3-2*F(5,16))-GMAX**2/GMIN*F(5,32)-4*GMAX*F(1,4)>0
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
  W=[wt(GMIN**2*min(x*y for x,y in a[k:k+2]),True) for k in range(0,8,2)]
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
  L0=-F(nn,Nfac)*wt(GMAX**2*min(mean,d1),False)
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
  if max(d)<310 and (vv>0 or max(d)<3):heappush(Q,(-vv,next(CLOCK),d,q,l,h))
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
from math import factorial
from functools import lru_cache
import os
AEXP=20;DEXP=8
LEAD=10
assert AEXP%2==DEXP%2==LEAD%2==0
x0=F(1,2**AEXP);d0=F(1,2**DEXP);L0=F(2**LEAD)
assert x0*L0<=d0
p=F(13,2)
def exp2pow(x,e):
 # Exact fractional power for square dyadic data.
 e=F(e);q=F(x)
 if e.denominator==1:return q**int(e)
 assert e.denominator==2
 a=isqrt(q.numerator);b=isqrt(q.denominator)
 assert a*a==q.numerator and b*b==q.denominator
 return F(a,b)**e.numerator
@lru_cache(None)
def b_int(a,b):
 assert a.denominator==1 and min(a,b)>0
 return F(factorial(int(a)-1))/prod(b+j for j in range(int(a)))
@lru_cache(None)
def b_half(a,b):
 assert min(a,b)>0 and a.denominator==b.denominator==2
 def gr(a):
  m=int(a-F(1,2));return F(factorial(2*m),4**m*factorial(m))
 return gr(a)*gr(b)/factorial(int(a+b)-1)
@lru_cache(None)
def layer(j,k):
 a,b=F(j+1),F(k+1)
 return b_int(b,p-b)*b_half(a+b-p,p-a)
def cutoff_layer(j,k):
 # Full beta has one pi; tail beyond either U or V length L0 is rational times a power.
 high=layer(j,k)*hi[0]
 low=layer(j,k)*lo[0]
 for a,b in [(F(j+1),F(k+1)),(F(k+1),F(j+1))]:
  low-=b_int(b,p-b)*exp2pow(L0,a-p)/(p-a)
 return max(F(0),low),high
@lru_cache(None)
def positive_higher(i,j,k):
 s=i+j+k-11;assert s>0
 if j<6 and k<6:return x0**s*layer(j,k)*hi[0]
 a,b=F(j+1),F(k+1)
 u,v=max(F(0),a-p),max(F(0),b-p)
 assert s-u-v>=0,(i,j,k)
 fa=1/abs(a-p);fb=1/abs(b-p)
 whole=x0**s*(1/a+1/b)/(a+b-p)
 whole+=exp2pow(d0,u)*exp2pow(x0,s-u)*fa/b
 whole+=exp2pow(d0,v)*exp2pow(x0,s-v)*fb/a
 whole+=exp2pow(d0,u+v)*exp2pow(x0,s-u-v)*fa*fb
 return whole
den_scale=Q0*L
Pu=Pl=Ph=F()
for (i,j,k),v in B0.items():
 if not v:continue
 c=F(v)*den((i,j,k))/den_scale
 s=i+j+k-11;assert s>=0
 if not s:
  Lo,Hi=cutoff_layer(j,k)
  if c>0:Pu+=c*Hi
  else:Pl+=c*Lo
 elif c>0:Ph+=c*positive_higher(i,j,k)
# S2=3 at origin. Upper geometry at the positive-large collar;
# negative leading terms use only a much smaller scaled sub-square.
PUP=(Pu+Ph)*wt(GMIN**2*S([1-d0,1-d0],1-x0),True)
NUP=Pl*(1-x0)**D[0]*(1-x0*L0)**sum(E)*wt(GMAX**2*3,False)
CL=PUP+NUP
print('single x collar analytic square',AEXP,DEXP,LEAD,'layers+/-/higher',float(Pu),float(Pl),float(Ph),'corner upper',float(CL),flush=True)
# Finite outer y,z cover with x uniformly in [0,x0].
Xbounds=(F(0),x0);NX=AEXP
BX=B0
for _ in range(NX):BX=split_B(BX,0)[0]
CS={(j,k):max(BX.get((i,j,k),0) for i in range(D[0]+1)) for j,k in product(range(E[0]+1),range(E[1]+1))}
# Reconstruct 3D box controls only for a box on either single edge.
@lru_cache(maxsize=48)
def edge_restrict(dy,iy,dz,iz):
 if dy:
  P=edge_restrict(dy-1,iy//2,dz,iz)
  return split_B(P,1)[iy%2]
 if dz:
  return split_B(edge_restrict(dy,iy,dz-1,iz//2),2)[iz%2]
 return BX
def edge_val(lo,hi,parts):
 axis=0 if lo[0]==0 else 1;other=1-axis
 assert lo[axis]==0 and lo[other]>0
 w=hi[axis]; zz=lo[other]
 f=wt(GMIN**2*zz*S([1-x for x in hi],1-x0),True)
 W=edge_restrict(parts[0],int(lo[0]*2**parts[0]),parts[1],int(lo[1]*2**parts[1]))
 s=F()
 for k,c in W.items():
  if c<=0:continue
  i,j=k[0],k[1+axis]
  if j<6:
   assert i+j>=6,(k,lo,hi)
   z=exp2pow(x0,F(j+1)-p)*b_int(F(j+1),p-j-1)/w**j
  else:
   # use a directed root on this dyadic width (possibly nonsquare).
   r0=2**750;N=isqrt(w.numerator*r0**2//w.denominator)
   z=F(r0,N)/w**5/(j+1-p)
  s+=c*comb(D[0],i)*comb(E[axis],j)*z
 return f*s*(hi[other]-lo[other])/(Q0*L*(1+E[other])*2**(NX*D[0]+sum(E[i]*parts[i] for i in range(2))))
CLOCK=count();INT=1<<95;H=[];T=0;V=F(0)
def choose(q,lo,hi,parts):
 global T,V
 area=prod(b-a for a,b in zip(lo,hi));V+=area
 if lo==[0,0]:
  assert hi==[d0,d0]
  T+=ub(CL);return
 if (not lo[0]) or (not lo[1]):
  vv=edge_val(lo,hi,parts);edge=True
 else:
  vv,_=val(q,lo,hi,parts);edge=False
 n=ub(vv);T+=n
 if n>0 or max(parts)<4:heappush(H,(-n,next(CLOCK),parts,q,lo,hi,edge))
def cut(q,lo,hi,parts,axis):
 l=list(lo);h=list(hi)
 l[axis]=h[axis]=(lo[axis]+hi[axis])/2
 a,b=split_2(q,axis);d=list(parts);d[axis]+=1
 return [(a,lo,h,d),(b,l,hi,d)]
def quad(q,lo,hi,parts):
 return [t for p in cut(q,lo,hi,parts,0) for t in cut(*p,1)]
def seed(q,lo,hi,parts):
 if lo==[0,0] and hi[0]>d0:
  for row in quad(q,lo,hi,parts):seed(*row)
 else:choose(q,lo,hi,parts)
seed(CS,[F(0)]*2,[F(1)]*2,[0,0])
for n in range(3000):
 assert V==1
 if T<-INT//1000:break
 if n%30==0:print('direct collar beta budget',n,float(F(T,INT)),flush=True)
 v,_,parts,q,lo,hi,edge=heappop(H);T+=v;V-=prod(b-a for a,b in zip(lo,hi))
 if hi==[1,1] and lo[0] and lo[1]:
  rr=quad(q,lo,hi,parts)
 elif edge:rr=cut(q,lo,hi,parts,0 if not lo[0] else 1)
 else:
  axis=max(range(2),key=lambda i:(hi[i]-lo[i])/min(lo[i],1-hi[i]) if hi[i]<1 else F(1,10**9))
  rr=cut(q,lo,hi,parts,axis)
 for row in rr:choose(*row)
assert V==1 and T<-INT//1000
print('DIRECT SHAPE-ROBUST SMALL-X COLLAR COVER',AEXP,DEXP,LEAD,'refinements',n,'upper',F(T,INT),flush=True)

# The one direct analytic collar replaces all logarithmic x bands below 2^-20.
results=[T]
for j in range(5,AEXP+1):
 v,n=certificate(1,j,1500)
 assert 0<n<1500 and v<-INT//100000
 results.append(v)
 print('ordinary central-to-collar bridge',j,n,v,flush=True)
for j in range(1,8):
 v,n=certificate(j,4,1000)
 assert 0<n<1000 and v<-INT//100000
 results.append(v)
 print('ordinary central band',j,n,v,flush=True)
assert len(results)==24 and max(results)<-INT//100000
print('DIRECT all-x sign on independent shape square; 1 collar and 23 finite bands; upper',F(max(results),INT),flush=True)

