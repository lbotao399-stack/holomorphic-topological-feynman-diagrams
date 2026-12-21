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

import os
from math import comb,prod,isqrt
from itertools import combinations
# Generic two independent triangle rates a=1+U,b=1+V; exact finite shape jets.
from sympy.polys.domains import QQ
rr,U,V=ring('U,V',QQ)
a0,b0=map(F,os.environ.get('CENTRE','1/4,1/4').split(','))
assert a0==b0
AA=a0*(1+V)*(1+U);BB=b0*(1+V)*(1-U);T=AA*BB+AA+BB;B=1+BB;C=1+AA
T0=a0*b0+a0+b0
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
assert len(const)==24
JET=int(os.environ.get('JET','16'))
def jet(P):return rr.from_dict({e:c for e,c in P.items() if sum(e)<=JET})
DT=T-T0;F0=rr.zero;F1=rr.one;DTP=rr.one
A0,B0=F(0),F(1)
for j in range(JET):
 DTP=jet(DT*DTP)
 rr0=-T0/(1+T0) if not j else F((-1)**j)/(1+T0)**(j+1)
 A0=((1-2*j)*A0+rr0)/(2*T0*(j+1));B0=(1-2*j)*B0/(2*T0*(j+1))
 F0+=A0*DTP;F1+=B0*DTP
vc=lambda c:F(int(getattr(c,'numerator',c)),int(getattr(c,'denominator',1)))
for E in (U,V):
 td=T.diff(E)
 for j,P in enumerate((F0,F1)):
  O0=2*T*(1+T)*P.diff(E)-td*(1+T)*P
  if not j:O0+=td*T
  assert all(not c or sum(e)>=JET for e,c in O0.items())
print('two-shape exact balanced normalization and angular jet ODE',flush=True)
rho=F(1,4)
assert 2*rho+rho**2+(1+rho)**2*rho**2<F(2,3)
radial_norm=lambda P:sum(abs(vc(c))*rho**sum(e) for e,c in P.items())
angular_abs={k:radial_norm(a)+3*radial_norm(b) for k,(a,b) in const.items()}
jets={k:(jet(a+b*F0),jet(b*F1)) for k,(a,b) in const.items()}
L=lcm(*(int(c.denominator) for v in jets.values() for P in v for c in P.values()))
allj=[(i,j) for i in range(JET+1) for j in range(JET+1-i)]
idxj={e:i for i,e in enumerate(allj)}
ug,vg=ring('U,V',ZZ)[1:];Rjet=ug.ring
seed={k:tuple(Rjet.from_dict({e:int(c*L) for e,c in P.items()}) for P in ps) for k,ps in jets.items()}
@lru_cache(None)
def js(n,m,k,l):
 if not (n or m): return seed[k,l]
 if n:aa=js(n-1,m,k,l);ax=(1+ug)*(1+vg)
 else:aa=js(n,m-1,k,l);ax=(1-ug)*(1+vg)
 return tuple(Rjet.from_dict({e:c for e,c in (P*ax).items() if sum(e)<=JET}) for P in aa)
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
 u=angular_abs[k,l]*L*(1+rho)**(2*(n+m))*a0**n*b0**m
 return (u.numerator+u.denominator-1)//u.denominator
def normkey(k):return ceilnorm(k[0]+k[1],k[2]+k[3],*k[6:])
# A polynomial coefficient of total degree j has absolute value <= norm*rho^(-j).
jetnorm={k:max(radial_norm(P) for P in data) for k,data in seed.items()}
@lru_cache(None)
def jceil(n,m,k,l):
 u=jetnorm[k,l]*(1+rho)**(2*(n+m))*a0**n*b0**m*Scl
 return (u.numerator+u.denominator-1)//u.denominator
Scl=a0.denominator**D[0]*b0.denominator**D[1]
L*=Scl
Bnd=sum(abs(c)*jceil(k[0]+k[1],k[2]+k[3],*k[6:])*2**(sum(D)-sum(k[:6])) for k,c in K.items())*4**JET
bits=Bnd.bit_length()+7;base=2**bits; mask=base-1
assert 68*Bnd<base
powers=[base**j for j in range(len(allj))]
@lru_cache(None)
def packed_raw(n,m,k,l):
 return tuple(sum(c*powers[idxj[e]] for e,c in P.items()) for P in js(n,m,k,l))
# Shape monomial factors a0^n b0^m are rational; global numerator scale clears them.
@lru_cache(None)
def packed(n,m,k,l):
 c=F(Scl)*a0**n*b0**m
 assert c.denominator==1
 return tuple(int(c)*v for v in packed_raw(n,m,k,l))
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
assert D[0]==D[1]
def decode(q):
 r={};j=0
 while q:
  t=q&mask
  if t>=base//2:t-=base
  if t:r[allj[j]]=t
  assert abs(t)<=34*Bnd
  q=(q-t)>>bits;j+=1
  assert j<=len(allj)
 return r
# Exact outward base phi(T0) from rational square-root and alternating atan bounds.
def _alt(q,n=100):
 assert abs(q)<=F(1,2)
 a=sum(F((-1)**k,2*k+1)*q**(2*k+1) for k in range(n));b=a+F((-1)**n,2*n+1)*q**(2*n+1);return min(a,b),max(a,b)
a,b=_alt(F(1,5),60);c,d=_alt(F(1,239),24)
PI=(16*a-4*d,16*b-4*c)
def atan(q):
 if q<0:
  a,b=atan(-q);return -b,-a
 if q>1:
  a,b=atan(1/q);return PI[0]/2-b,PI[1]/2-a
 if q>F(1,2):
  a,b=_alt((q-1)/(q+1));return PI[0]/4+a,PI[1]/4+b
 return _alt(q)
R0=1<<150;w=isqrt(T0.numerator*R0**2//T0.denominator)
flo,fhi=F(w,R0),F(w+1,R0)
phi0,phi1=flo*atan(1/fhi)[0],fhi*atan(1/flo)[1]
# Round to a fixed denominator to keep exact cubature denominators modest.
K0=10**28
phi0=F(phi0.numerator*K0//phi0.denominator,K0)
phi1=F(phi1.numerator*K0//phi1.denominator+1,K0)
def bounds(t,ru,rv):
 radius=max(ru,rv)
 aa,bb,M=t;a=decode(aa);b=decode(bb)
 out=F(M)*(radius/rho)**(JET+1)
 for e in set(a)|set(b):
  v0,v1=a.get(e,0),b.get(e,0)
  x,y=sorted((v0+v1*phi0,v0+v1*phi1))
  out+=max(abs(x),abs(y))*ru**e[0]*rv**e[1] if any(e) else y
 return out

from heapq import heappush,heappop
from itertools import count
INT=1<<360
def iup(m):return -((-m.numerator*INT)//m.denominator)
@lru_cache(None)
def wt(x,up):
 assert x>0
 K=1<<100;n=isqrt(x.numerator*K*K//x.denominator)
 return F(K,n if up else n+1)/x**6
@lru_cache(None)
def Beta(H,J):
 v=1/H
 for j in range(1,J):v*=j/(H+j)
 return v
FPROD=prod(d+1 for d in D)
corners=list(product((0,1),repeat=3))
NPROD=prod(d+2 for d in D)

def S(a,b,X):
 x,y,z=X
 return a*x*y+b*z*(x+y)
def Dp(a,b,X):return S(a,b,X)*S(a,b,[1-x for x in X])
def den(D,k):return prod(comb(d,j) for d,j in zip(D,k))
def split1(z):
 d=len(z)-1; L=[0]*(d+1);R=[0]*(d+1)
 for j in range(d+1):
  L[j]=z[0]<<(d-j);R[d-j]=z[-1]<<(d-j)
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
def herm_mom(d,k):
 w1=F(k+1,d+2)
 w2=w1*F(k+2,d+3)
 w3=w2*F(k+3,d+4)
 a=w1-F(1,2);b=w2-w1+F(1,4);c=w3-F(3,2)*w2+F(3,4)*w1-F(1,8)
 return 2*b-4*c,2*b+4*c,1-4*b,a-4*c
HM0=[[herm_mom(d,k) for k in range(d+1)] for d in D]
HU=[lcm(*(x.denominator for q in Ms for x in q)) for Ms in HM0]
HM=[[tuple(int(x*H) for x in q) for q in Ms] for H,Ms in zip(HU,HM0)]
def interval(radius,cap=350):
 ru,rv=radius
 cl,ch=a0*(1-rv),a0*(1+rv)
 alo,blo=cl*(1-ru*ru),F(1)
 ahi,bhi=ch,F(1)
 sp0=[alo,blo,blo];sp1=[ahi,bhi,bhi]
 e=ru
 Kq=1<<95
 def ip(x,up):
  r=isqrt(x.numerator*Kq*Kq//x.denominator)
  return F(Kq,r+(0 if up else 1))/x**6
 e0=(ip(1-e,True)+ip(1+e,True))/2-1
 e1=(ip(1-e,True)-ip(1+e,False))/2
 def J(x,y,s):
  return (x[0]+s*y[0],x[1]+s*y[1],x[2]+y[2])
 def ub(x):return bounds(x,ru,rv)
 P0={}
 for x in set(PK)|{(y,x,z) for x,y,z in PK}:
  a=PK.get(x,(0,0,0));b=PK.get((x[1],x[0],x[2]),(0,0,0))
  q=J(a,b,1);r=J(a,b,-1)
  assert all(e[0]%2==0 for P in q[:2] for e in decode(P))
  assert all(e[0]%2==1 for P in r[:2] for e in decode(P))
  u=ub(q);l=ub((-q[0],-q[1],q[2]))
  v=ub(r);w=ub((-r[0],-r[1],r[2]))
  P0[x]=(u+e0*max(u,0)+e1*max(v,w))/(2*den(D,x)*L)
 Q0=lcm(*(p.denominator for p in P0.values()))
 P={k:int(v*Q0) for k,v in P0.items()}
 F0=prod(d+1 for d in D);N0=prod(d+2 for d in D)
 corners=list(product((0,1),repeat=3))
 def singular(B,lo,hi):
  dark=sum(t==1 for t in hi)>=2
  G=[1-v for v in hi] if dark else lo
  H=[1-v for v in lo] if dark else hi
  delta=hi[0]-lo[0]
  assert all(hi[i]-lo[i]==delta for i in range(3))
  ids=[i for i,u in enumerate(G) if not u];assert len(ids) in (2,3)
  comp=S(alo,blo,[1-h for h in H]);sat=F()
  sc={(0,1):sp0[0],(0,2):sp0[1],(1,2):sp0[2]}
  if len(ids)==3:
   for k,c in B.items():
    if c<=0:continue
    v=tuple(D[j]-k[j] if dark else k[j] for j in range(3))
    zz=F()
    for j,l,m in permutations(range(3)):
     d0=F(sum(v)+3)-13;d1=F(v[l]+v[m]+2)-F(13,2)
     assert min(d0,d1)>0
     zz+=wt(comp*sc[tuple(sorted((j,l)))]*delta**2,True)*Beta(d0,D[j]-v[j]+1)/(d1*(v[m]+1))
    sat+=c*den(D,k)*zz
  else:
   i,j=ids;k=next(t for t in range(3) if t not in ids)
   sc={(0,1):sp0[0],(0,2):sp0[1],(1,2):sp0[2]}
   f1=wt(comp*G[k]*delta*sc[tuple(sorted((i,k)))],True)
   f2=wt(comp*G[k]*delta*sc[tuple(sorted((j,k)))],True)
   for e,c in B.items():
    if c<=0:continue
    v=tuple(D[j]-e[j] if dark else e[j] for j in range(3))
    d0,d1=v[i]+1,v[j]+1;q=F(d0+d1)-F(13,2)
    assert q>0
    sat+=c*comb(D[i],e[i])*comb(D[j],e[j])*(f1*Beta(q,D[i]-v[i]+1)/d1+f2*Beta(q,D[j]-v[j]+1)/d0)/(D[k]+1)
  return sat
 def calc(B,lo,hi,parts):
  DP=[Dp(alo,blo,v) for v in product(*zip(lo,hi))]
  if min(DP)==0:
   upper=singular(B,lo,hi)
  else:
   w=[wt(v,True) for v in DP];V=[0]*8
   for k,c in B.items():
    if c<=0:continue
    for i,b in enumerate(corners):
     V[i]+=c*prod(k[j]+1 if b[j] else D[j]+1-k[j] for j in range(3))
   upper=sum(a*b for a,b in zip(w,V))/(F0*N0)
   def s0(i):
    return (hi[i]-lo[i])/max(F(1,32),min(lo[i],1-hi[i]))
   axis=max(range(3),key=s0);ix=[i for i in range(3) if i!=axis]
   tt=list(product((0,1),repeat=2));VV=[[0,0,0,0] for _ in tt]
   for k,c in B.items():
    if c<=0:continue
    m4=HM[axis][k[axis]]
    for rr,bb in enumerate(tt):
     z=c*prod(k[i]+1 if u else D[i]+1-k[i] for i,u in zip(ix,bb))
     for j in range(4):VV[rr][j]+=z*m4[j]
   hu=F()
   for v,bb in zip(VV,tt):
    Y=[F()]*3
    for i,u in zip(ix,bb):Y[i]=(lo,hi)[u][i]
    ds=[]
    for z in (lo[axis],hi[axis],(lo[axis]+hi[axis])/2):
     Y[axis]=z;ds.append(Dp(alo,blo,Y))
    d0,d1,dm=ds
    a,b,c,e=v;fp=c-e*F(13,2)*(d1-d0)/dm
    hu+=a*wt(d0,True)+b*wt(d1,True)+fp*wt(dm,fp>=0)
   upper=min(upper,hu/(F0*prod(D[i]+2 for i in ix)*HU[axis]))

  nn=sum(c for c in B.values() if c<0);lower=F()
  if nn:
   dx,dy,dz=[(D[i]+2)<<parts[i] for i in range(3)]
   ss=[int(v*(1<<parts[i]))*(D[i]+2) for i,v in enumerate(lo)]
   q0=lcm(*(u.denominator for u in sp1));mxy,mxz,myz=[int(v*q0) for v in sp1]
   U=0
   rx,ry,rz=[d+3 for d in D];rc=rx*ry*rz
   for k,c in B.items():
    if c>=0:continue
    x,y,z=[ss[i]+k[i]+1 for i in range(3)]
    X,Y,Z=dx-x,dy-y,dz-z
    a=mxy*x*y*dz+mxz*x*z*dy+myz*y*z*dx
    b=mxy*X*Y*dz+mxz*X*Z*dy+myz*Y*Z*dx
    vx,vy,vz=[(k[i]+1)*(D[i]+1-k[i]) for i in range(3)]
    rx0,ry0,rz0=x*X,y*Y,z*Z
    corr=mxy*mxy*dz*dz*rz*(vx*ry0*ry+vy*rx0*rx-vx*vy)
    corr+=mxz*mxz*dy*dy*ry*(vx*rz0*rz+vz*rx0*rx-vx*vz)
    corr+=myz*myz*dx*dx*rx*(vy*rz0*rz+vz*ry0*ry-vy*vz)
    corr+=mxy*mxz*vx*(y*Z+z*Y)*dy*dz*ry*rz
    corr+=mxy*myz*vy*(x*Z+z*X)*dx*dz*rx*rz
    corr+=mxz*myz*vz*(x*Y+y*X)*dx*dy*rx*ry
    assert 0<=corr<a*b*rc
    U+=c*(a*b*rc-corr)
   m=F(U,nn*(q0*dx*dy*dz)**2*rc);lower=F(nn,F0)*wt(m,False)
  return iup((upper+lower)*prod(b-a for a,b in zip(lo,hi))/(Q0*2**sum(a*b for a,b in zip(D,parts))))
 H=[];SEQ=count();tot=0;vol=F()
 def add(q,l,h,k):
  nonlocal tot,vol
  z=calc(q,l,h,k);tot+=z;vol+=prod(b-a for a,b in zip(l,h))
  if z>0 or max(k)<3:heappush(H,(-z,next(SEQ),q,l,h,k))
 def cut(q,l,h,k,axis):
  hl=list(h);lr=list(l);hl[axis]=lr[axis]=(l[axis]+h[axis])/2
  a,b=bsplit(q,axis);dd=list(k);dd[axis]+=1
  return [(a,l,hl,dd),(b,lr,h,dd)]
 def oct(q,l,h,k):
  L=[(q,l,h,k)]
  for i in range(3):L=[r for t in L for r in cut(*t,i)]
  return L
 for r in oct(P,[F(0)]*3,[F(1)]*3,[0,0,0]):add(*r)
 for n in range(cap):
  assert vol==1
  if n%30==0:print('moderate shape progress',a0,b0,radius,n,float(F(tot,INT)),flush=True)
  if tot<0:break
  if not H:break
  v,_,q,l,h,k=heappop(H);tot+=v;vol-=prod(b-a for a,b in zip(l,h))
  if min(Dp(alo,blo,X) for X in product(*zip(l,h)))==0:
   Z=oct(q,l,h,k)
  else:
   s=lambda i:(h[i]-l[i])/max(F(1,32),min(l[i],1-h[i]))
   Z=cut(q,l,h,k,max(range(3),key=s))
  for r in Z:add(*r)
 assert vol==1
 print('MODERATE 2D shape',a0,b0,radius,'refinements',n,'upper',float(F(tot,INT)),flush=True)
 return tot,n

assert a0==F(1,4) and b0==F(1,4)
U,N=interval((F(1,64),F(1,256)),125)
assert U<-F(INT,40000000000) and N<125
print('MODERATE COMPLETE 2D EXACT upper',F(U,INT), 'subdivisions',N,flush=True)


c0,c1=F(255,1024),F(257,1024)
assert c0*c0*(1-F(1,64)**2)>F(3,50)
assert (c1*c1+2*c1)*(1+c1)**2<F(9,10)
area=2*F(1,64)*(c1*c1-c0*c0)
assert area==F(1,32768)
print('physical mass upper',-area*F(1,40000000000)/c1**13*F(3,400)*F(10,9)**5,flush=True)
