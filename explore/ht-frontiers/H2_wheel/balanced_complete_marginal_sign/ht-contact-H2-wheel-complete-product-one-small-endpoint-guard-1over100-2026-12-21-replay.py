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
from math import factorial,comb
@lru_cache(None)
def gam(p):
 p=F(p)
 if p.denominator==1:
  if p<=0:return F(0),-1
  return F(factorial(int(p)-1)),0
 assert p.denominator==2
 if p==F(1,2):return F(1),1
 if p<F(1,2):a,k=gam(p+1);return a/p,k
 a,k=gam(p-1);return a*(p-1),k
@lru_cache(None)
def bta(p,q):
 a,e=gam(p);b,f=gam(q);c,g=gam(p+q)
 if g==-1:return F(0),0
 assert e!=-1 and f!=-1
 return a*b/c,e+f-g

from collections import Counter,defaultdict
@lru_cache(None)
def angular(k,l):
 A,x=bta(F(3,2)+k,6-k);B,y=bta(F(3,2)+l,6-l)
 assert x==y==0;return A*B

from math import comb,isqrt
from collections import defaultdict
@lru_cache(None)
def hp(b,e):
 e=F(e);b=F(b)
 if e.denominator==1:return b**e.numerator
 assert e.denominator==2
 K=1<<48
 s=isqrt(b.numerator*K*K//b.denominator)
 return b**(e.numerator//2)*F(s+1,K)
piu=F(3927,1250)
@lru_cache(None)
def Bu(a,b):
 x,j=bta(a,b);assert j in (0,2)
 return abs(x)*(piu if j else 1)
T0=F(1,25);C0=F(1,2)
def Uphi(r,p):return hp(r,p)
def rising(a,n):
 h=F(1)
 for z in range(n):h*=a+z
 return h
@lru_cache(None)
def yerr_bulk(i,j,a,b):
 M=F()
 for p in range(i+1):
  for q in range(j+1):
   u,v=p+1-a,q+1-b;B0=Bu(u,v)
   if not B0:continue
   w=u+v-1;assert w>=0 and w.denominator==1
   h=i+j-p-q
   if h:
    M+=B0*comb(i,p)*comb(j,q)*T0**(2*h-2)*(1+T0*T0)**int(w)
   elif w:
    M+=B0*w*(1+T0*T0)**int(w-1)
 return M
@lru_cache(None)
def yerr_patch(i,j,a,b):
 p=1-a;N=max(0,-(p.numerator//p.denominator))
 M=F()
 for n in range(N+1):
  S0=1/abs(rising(p,n+(n<N)))
  for r in range(min(i,n)+1):
   if n<N and r!=i:continue
   for s in range(min(j,n-r)+1):
    u=n-r-s
    C=S0*comb(n,r)*comb(n-r,s)*F(factorial(i),factorial(i-r))*F(factorial(j),factorial(j-s))*abs(rising(b,u))
    if n==N:C*=Bu(p+N,i-r+1)
    q1,q2=j-s,-b-u
    A=(1+T0*T0)**q1*hp(1+T0*T0,max(F(0),q2))
    if s+u:
     M+=C*A*T0**(2*(s+u-1))
    else:
     D0=q1*(1+T0*T0)**max(0,q1-1)*hp(1+T0*T0,max(F(0),q2))
     D1=abs(q2)*(1+T0*T0)**q1*hp(1+T0*T0,max(F(0),q2-1))
     M+=C*(D0+D1)
 return M
def zhalf(i,j,a,b):
 i,j=F(i),F(j)
 mu=i+1-a
 D0=hp(C0,min(F(0),j-b)) if b>=0 else hp(1+T0,-b)
 D1=abs(j-b)*hp(C0,min(F(0),j-b-1))
 D2=abs(b)*(hp(C0,min(F(0),j-b-1)) if b+1>=0 else hp(1+T0,-b-1))
 if mu<0:Z0=Bu(i+1,-mu);P=mu
 else:
  P=F(0)
  Z0=hp(C0,mu)/mu if a>=0 else hp(C0+T0,-a)*hp(C0,i+1)/(i+1)
 return mu,D0,D1,D2,Z0,P
def delt(i,a):
 mu=i+1-a;assert mu>=F(1,2)
 if a>=0:
  if mu==F(1,2):return (1/mu+a/(1-mu)),mu
  return a*hp(C0,mu-1)/(mu-1),F(1)
 h=-a
 if h>=1:return h*hp(C0+T0,h-1)*hp(C0,i+1)/(i+1),F(1)
 return h*hp(C0,i+h)/(i+h),F(1)

def wgt(rate,X,Y,c):
 if not c:return F(0)
 assert X>=0 and Y>=0 and rate>=F(-3,2),(rate,X,Y)
 return hp(T0,rate+F(3,2))*Bu(X+1,Y+1)*c
def zbnd(i,j,a,b,E,X,Y,mode):
 # rate exponent of every term is entered before subtracting t^(-3/2).
 out=F()
 for u,v,A,B,U,V in [(i,j,a,b,X,Y),(j,i,b,a,Y,X)]:
  mu,D0,D1,D2,Z,P=zhalf(u,v,A,B)
  if mode=='absolute':
   out+=wgt(E+P,U+P,V,D0*Z)
   continue
  # Base E>=-2. The companion shift costs t times the positive absolute kernel.
  out+=wgt(E+P+1,U+P,V,D2*Z)
  if mu>0:
   if E==-2:
    C,H=delt(F(u),A)
    out+=wgt(E+H,U+H,V,hp(C0,min(F(0),F(v)-B))*C)
   else:
    out+=wgt(E,U,V,hp(C0,min(F(0),F(v)-B))*Z)
   continue
  if E+mu>F(-5,2):
   out+=wgt(E+mu,U+mu,V,Z)
  if E==-2:
   assert mu==F(-1,2)
   out+=wgt(E+1,U+1,V,A*hp(C0,mu-1)/(1-mu))
   C,H=delt(F(u)+1,A)
   out+=wgt(E+H,U+H,V,D1*C)
  else:
   out+=wgt(E,U,V,hp(C0,mu)/(-mu))
   if mu+1<0:
    out+=wgt(E+mu+1,U+mu+1,V,D1*Bu(F(u)+2,-mu-1))
   else:
    out+=wgt(E,U,V,D1*hp(C0,mu+1)/(mu+1))
 return out
zbnd=lru_cache(None)(zbnd)

M=defaultdict(F)
for e,c in Qsym.items():
 m,n=(e[1],e[0],e[4]),(e[2],e[7],e[6]);k,l=e[3],e[5]
 a,b=F(21,2)-sum(m),F(21,2)-sum(n)
 i,j=5-m[1],5-n[1];Z0,Z1=5-m[2],5-n[2]
 X,Y=5-m[0],5-n[0]
 E=3+k+m[1]+n[1]-m[0]-n[0]
 mu,nu=i+1-a,j+1-b
 A0=angular(k,l)
 Ra=(1+T0*T0)**(k+l);Rb=hp(1-T0,-F(3,2)-k)
 Da=(k+l)*T0*(1+T0*T0)**max(0,k+l-1)*Rb+Ra*(F(3,2)+k)*hp(1-T0,-F(5,2)-k)
 for r,s,J,Jerr in [(F(0),F(0),Bu(mu,nu),yerr_bulk(i,j,a,b)),(mu,F(0),Bu(i+1,-mu),yerr_patch(i,j,a,b)),(F(0),nu,Bu(j+1,-nu),yerr_patch(j,i,b,a))]:
  W=E+2*(r+s)
  Args=(Z0+r,Z1+s,a+r,b+s)
  V0=zbnd(*Args,W,X+r,Y+s,'error')
  V1=zbnd(*Args,W+1,X+r,Y+s,'absolute')
  V2=zbnd(*Args,W+2,X+r,Y+s,'absolute')
  M['z correction']+=abs(c)*A0*J*V0
  M['angle correction']+=abs(c)*A0*J*Da*V1
  M['y correction']+=abs(c)*A0*Jerr*Ra*Rb*V2
print("rigorous hyperbola finite chart reminder constant",T0,float(sum(M.values())),{k:float(v) for k,v in M.items()},flush=True)

def ata(q,n):
 x=F(1,q);a=sum((-1)**j*x**(2*j+1)/F(2*j+1) for j in range(n));b=a+(-1)**n*x**(2*n+1)/F(2*n+1)
 return tuple(sorted((a,b)))
a,b=ata(5,12);d,e=ata(239,6)
assert F(314159,100000)<16*a-4*e<16*b-4*d<F(3927,1250)
assert sum(M.values())<F(49,5)
A=F(314159,100000)*F(512,31185)
B=F(314159,100000)**2*F(22144,525525)+F(314159,100000)*F(108544,6081075)
assert -A-B/10+F(49,500)<0
print("strict F(t,1/t)<0 on 0<t<=1/100, complete two-term endpoint bound PASS")
