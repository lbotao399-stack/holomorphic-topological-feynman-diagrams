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
@lru_cache(None)
def rat(n):
 if n<=0:return sum(F(comb(-n,j),2*j+1) for j in range(-n+1)),F(0)
 if n==1:return F(0),F(1,4)
 a,b=rat(n-1);c=F(2*n-3,2*n-2)
 return F(1,(2*n-2)*2**(n-1))+c*a,c*b
@lru_cache(None)
def i_s(j,a,b):
 m=F(j)-a+F(1,2);n=F(j)-a-b+2
 assert m>=0 and m.denominator==n.denominator==1
 m,n=int(m),int(n);fac=F(2)**(j-a-b+2)
 v=[F(),F()]
 for k in range(m+1):
  c=fac*comb(m,k)*(-1)**(m-k);u=rat(n-k)
  for x in range(2):v[x]+=c*u[x]
 return tuple(v)
@lru_cache(None)
def half(m,n,r,s,a,b):
 C={}
 for j in range(r+1):
  for k in range(s+1):
   bb,flag=bta(m+j+1,n+k+1);assert flag==0
   exp=m+n+j+k+1
   C[exp]=C.get(exp,0)+comb(r,j)*comb(s,k)*(-1)**(j+k)*bb
 out=[F(),F()]
 for j,c in C.items():
  A=i_s(j,a,b)
  for k in range(2):out[k]+=c*A[k]
 return tuple(out)
@lru_cache(None)
def moment(m,n,r,s,a,b,p,q):
 m+=p;n+=p;r+=q;s+=q;a+=p;b+=q
 u=half(m,n,r,s,a,b);v=half(r,s,m,n,b,a)
 return tuple(x+y for x,y in zip(u,v))
@lru_cache(None)
def jeven(k,l,E):
 if E<0:return F(0)
 _,Q=TC(k,l)
 return F(1,2)*sum(F(int(c.numerator),int(c.denominator))*comb(6+E-j,6)*(-1)**(E-j) for (j,),c in Q.items() if j<=E)
import sympy as S
w=S.symbols('w')
@lru_cache(None)
def jodd(k,l,E):
 if E<4:return F(0)
 P,Q=({j[0]:F(int(c.numerator),int(c.denominator)) for j,c in r.items()} for r in TC(k,l))
 def hp(a,n):
  if n<0:return F()
  return sum(binomq(a,i)*F((-1)**(n-i)*comb(6+n-i,6),2**i) for i in range(n+1))
 A=sum(c*hp(F(-1,2),E+1-j) for j,c in P.items())/2
 B=F()
 for j,c in Q.items():
  if j>E:continue
  for k in range(E-j+1):
   for r in range(min(k,E-j-k)+1):
    B+=c*F((-1)**k*comb(k,r)*2**(k-r),2*k+1)*hp(F(1,2),E-j-k-r)
 return A-B

x,h,r=S.symbols('x h r',real=True)
@lru_cache(None)
def az_coeff(m):
 if m==0:return {1:F(1,2)},F(1,2)
 R,A=az_coeff(m-1);z=F(2*m-1,2*m+2); P={i:c*z for i,c in R.items()}
 P[2*m-1]=P.get(2*m-1,0)-F(1,2*m+2)
 P[2*m+1]=P.get(2*m+1,0)+F(1,2*m+2)
 return P,A*z
@lru_cache(None)
def halfmom(k):
 return F(comb(2*k-2,k-1),2*4**(k-1))
@lru_cache(None)
def conv(n,m):
 return tuple(sum(comb(n,j)*comb(m,k-j)*2**(k-j) for j in range(max(0,k-m),min(n,k)+1)) for k in range(n+m+1))
def eval_endpoint(D):
 term=defaultdict(F)
 END=F()
 for b,P in D.items():
  C=defaultdict(F)
  n=int(b-F(3,2));assert n==b-F(3,2)
  for (i,j),z in P.items():
   if j%2 or not z:continue
   z=F(int(z.numerator),int(z.denominator));U,V=az_coeff(j//2)
   C[i]+=z*V
   for j0,c in U.items():
    if c:term[n-i,i-j0-1,1]+=8*z*c
  for i,c in C.items():
   for j in range(i+1):
    v=2*c*comb(i,j)*2**(i-j)*(-1)**j/F(b-j-1)
    term[n-j,-1,0]+=2*v
    END-=v*F(2)**(j+1-b-F(1,2))/2
 term={k:c for k,c in term.items() if c}
 a=-min(0,min(k[0] for k in term));b=-min(0,min(k[1] for k in term));J=defaultdict(F)
 for (n,m,p),v in term.items():
  for h,c in enumerate(conv(n+a,m+b)):J[h+p]+=v*c
 J={k:c for k,c in J.items() if c}
 A=[sum(c*comb(n,k)*(-1)**(n-k) for n,c in J.items() if n>=k) for k in range(a)]
 Z=[sum(c*comb(n,k)*(-1)**(n-k)/F(2**n) for n,c in J.items() if n>=k) for k in range(b)]
 vat=F();vbt=F()
 for j in range(a):
  C=sum(A[i]*(-1)**b*comb(b+j-i-1,j-i)*2**(j-i) for i in range(j+1)) if b else A[j]
  vat+=C*halfmom(a-j)
 for j in range(b):
  C=2**a*sum(Z[i]*(-1)**(j-i)*comb(a+j-i-1,j-i) for i in range(j+1)) if a else Z[j]
  vbt+=C*halfmom(b-j)
 print("endpoint poles order",a,b,"combined numerator degree",max(J),flush=True)
 return S.Rational(vat)+S.sqrt(2)*(S.Rational(END)+S.Rational(vbt)/2)
@lru_cache(None)
def binomq(q,n):
 p=F(1)
 for j in range(n):p*=F(q-j,j+1)
 return p
@lru_cache(None)
def rowcoef(g,m,n,k,l):
 # Angle includes factor pi for even and sqrt(2) for odd; return grouped algebraic remainder.
 a,b=F(21,2)-sum(m),F(21,2)-sum(n);i,j=5-m[2],5-n[2];q0=m[2]+n[2]-1
 isint=g.denominator==1
 M=(5-m[0],5-m[1],5-n[0],5-n[1],a,b)
 A=[F(),F()];P=[]
 mu,nu=i+1-a,j+1-b
 for T in range(max(0,int(g-q0)+1)):
  e=g-q0-T
  if e<0:continue
  V=jeven(k,l,int(e)) if isint else jodd(k,l,int(e-F(1,2)))
  if not V:continue
  for r in range(T+1):
   s=T-r;B,z=bta(mu-r,nu-s)
   if not B:continue
   assert z==2
   coef=B*V*binomq(-a,r)*binomq(-b,s)
   for h,u in enumerate(moment(*M,r,s)):A[h]+=coef*u
 for t in range(max(0,int(g-q0-mu)+1)):
  e=g-q0-mu-t
  if e<0:continue
  V=jodd(k,l,int(e-F(1,2))) if isint else jeven(k,l,int(e))
  if not V:continue
  for m0 in range(t+1):
   n0=t-m0
   B,z=bta(F(i+m0+1),-mu-m0);assert z==0
   coef=B*V*binomq(-b,n0)*(-1)**m0*binomq(j-b-n0,m0)
   P.append((5-m[0]+mu+m0-F(1,2),5-m[1]+mu+m0-F(1,2),5-n[0]+n0,5-n[1]+n0,sum(m)-4+m0,b+n0,coef))
 return A,P
rr0,v,z=ring('v z',QQ)
@lru_cache(None)
def patchpoly(m,n,r,s,P):
 assert m.denominator==n.denominator==1 and min(m,n,r,s,P)>=0
 return v**P*(1+z)**int(m)*(1-z)**int(n)*(1-v*(1+z)*F(1,2))**r*(1-v*(1-z)*F(1,2))**s/F(2**int(m+n+2))

# Collect exact absolute coefficient weights before evaluating geometric moments.
N0=25
Rmax=F(183,500)
piu=F(3927,1250);pil=F(314159,100000)
sq2l=F(1414213562373095,10**15);sq2u=F(1414213562373096,10**15)
iu=F(7071067811865476,10**16);assert iu*iu>F(1,2)
@lru_cache(None)
def AP(k,l):
 P,Q=TC(k,l);C=1+B;W=1+B/2
 PP,v=divmod(P,C**6);assert not v
 QQ,v=divmod(Q,C**7);assert not v
 m=[sum(F(comb(j,h),2**j*(2*h+1)) for h in range(j+1)) for j in range(6)]
 Q0=PP-2*B*C*W*QQ*sum((-1)**j*m[j]*B**j for j in range(5))
 assert all(r[0]>=5 for r in Q0)
 t0=[(2*j,0,abs(F(int(c.numerator),int(c.denominator)))*piu/2) for (j,),c in QQ.items()]
 q1=defaultdict(F)
 for (j,),c in Q0.items():q1[2*j-1]+=abs(F(int(c.numerator),int(c.denominator)))*iu
 for (j,),c in (2*B*W*QQ).items():q1[9+2*j]+=abs(F(int(c.numerator),int(c.denominator)))*iu*m[5]
 return tuple(t0)+tuple((e,1,c) for e,c in q1.items())
@lru_cache(None)
def km(v,k):
 p=F(1)
 for j in range(k):p*=F(v+j,2*(j+1))
 return p
@lru_cache(None)
def om(k,l,p,v):
 z=F()
 for e,h,c in AP(k,l):
  j=p+e
  if j>N0:
   z+=c*Rmax**j;continue
  Q=(N0-j)//2+1
  if h:
   z+=c*Rmax**(j+2*Q)*sum(km(v+F(1,2),k) for k in range(Q+1))
  else:
   z+=c*Rmax**(j+2*Q)*km(v,Q)
 return z
BULK=defaultdict(F);EO=defaultdict(F)
for e,c in Qsym.items():
 m,n=(e[1],e[0],e[4]),(e[2],e[7],e[6]);k,l=e[3],e[5]
 C=abs(c);a,b=F(21,2)-sum(m),F(21,2)-sum(n);i,j=5-m[2],5-n[2];q0=m[2]+n[2]-1
 M=(5-m[0],5-m[1],5-n[0],5-n[1],a,b)
 for aa in range(i+1):
  for bb in range(j+1):
   p,q=aa+1-a,bb+1-b
   be0,sg=bta(p,q)
   if not be0:continue
   assert sg==2 and p+q>=1
   g=int(p+q-1)
   d=C*abs(be0)*piu*comb(i,aa)*comb(j,bb)
   for r0 in range(g+1):
    for r1 in range(g-r0+1):
     v0,v1=i-aa+r0,j-bb+r1
     w0=om(k,l,2*(q0+v0+v1)-4,F(0))
     BULK[M+(v0,v1)]+=d*comb(g,r0)*comb(g-r0,r1)*w0
 for m,n in [(m,n),(n,m)]:
  a,b=F(21,2)-sum(m),F(21,2)-sum(n);i,j=5-m[2],5-n[2];mu=i+1-a
  for aa in range(i+1):
   for bb in range(j+1):
    p,h=aa+1-a,bb-b
    acc=C*comb(i,aa)*comb(j,bb)
    r0=0
    while True:
     theta=h-r0;zl=max(0,-((-theta.numerator)//theta.denominator));theta0=zl-theta
     alpha=mu+r0
     k0=int(2*(q0+alpha+j-bb))-4
     d=acc/abs(p+r0)
     for u0 in range(zl+1):
      w0=om(k,l,k0+2*u0,theta0)
      f=d*comb(zl,u0)*w0
      if p+r0>0:f*=F(1,2)**u0
      out=j-bb+(u0 if p+r0<0 else 0)
      EO[m[1]+r0,m[0]+r0,5-n[0]+out,5-n[1]+out,sum(m)-4+r0,b+out]+=f
     if p+r0>0:break
     acc*=abs((h-r0)/(p+r0))
     r0+=1
M0=F()
for e,c in BULK.items():
 if not c:continue
 A,B=moment(*e)
 M0+=c*(A+B*(piu if B>=0 else pil))
D=defaultdict(lambda:rr0.zero)
for (ii,jj,rx,sx,PP,be),c in EO.items():
 if c:D[be]+=c*patchpoly(F(ii),F(jj),rx,sx,PP)
P=eval_endpoint(D);a=F(P.coeff(S.sqrt(2)));b=F(S.expand(P-a*S.sqrt(2)))
E0=piu*(b+a*(sq2u if a>=0 else sq2l))
print("directed absolute positive-real truncation remainder",N0,float(M0),float(E0),float(M0+E0),flush=True)

assert sq2l*sq2l<2<sq2u*sq2u
def ata(q,n):
 x=F(1,q);v=sum((-1)**j*x**(2*j+1)/F(2*j+1) for j in range(n));w=v+(-1)**n*x**(2*n+1)/F(2*n+1)
 return tuple(sorted((v,w)))
a,b=ata(5,12);c,d=ata(239,6)
assert pil<16*a-4*d<16*b-4*c<piu
assert 0<M0+E0<F(37,1000)
print("DIRECTED REAL ABSOLUTE TAYLOR TAIL N25 < 37/1000 on w<=183/500 PASS")
