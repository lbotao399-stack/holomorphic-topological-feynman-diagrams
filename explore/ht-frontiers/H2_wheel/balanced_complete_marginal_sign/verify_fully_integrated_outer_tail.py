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
from functools import lru_cache
from math import comb, factorial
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

from sympy.polys.domains import QQ
A0=S.symbols('a',positive=True);D0=A0+1;lens=[F(0),F(1),A0,D0]
FF=QQ.frac_field(A0)
x,u,w,v=S.symbols('x u w v')
@lru_cache(None)
def Ppoly(A,Z,B,C,j):
 xl=0 if j==0 else (u-1)/A0
 xh=u/A0 if j<2 else 1
 P=S.Poly(x**A*(1-x)**B*(u-A0*x)**Z*(1-u+A0*x)**C,x)
 G=sum(d*(xh**(i+1)-xl**(i+1))/(i+1) for (i,),d in P.terms())
 return {i:FF.from_sympy(c) for (i,),c in S.Poly(G,u).terms()}
out=[defaultdict(lambda:FF.zero) for _ in range(3)]
for e,c in lead.items():
 (mx,my,mz),(nx,ny,nz)=(e[1],e[0],e[4]),(e[2],e[7],e[6])
 U,V=F(21,2)-(mx+my+mz),F(21,2)-(nx+ny+nz)
 A,Z,B,C=5-mx,5-mz,5-nx,5-nz
 YY=Bhalf(F(mx+mz)-F(9,2),F(nx+nz)-F(9,2))
 k,l=e[3],e[5]
 ANG=D0**k*Bint(6-k,F(3,2)+k)*Bint(6-l,F(3,2)+l)
 fac=c*YY*ANG*A0**(A+B)
 for j in range(3):
  for d,g in Ppoly(A,Z,B,C,j).items():
   t=U+V-2-d;k0=F(1,2)-U+d;assert t.denominator==k0.denominator==1
   out[j][int(k0),int(t)]+=g*FF.from_sympy(fac*2*D0**int(1-U-V+d))
assert len(lead)==816
vals=[]
for j,oo in enumerate(out):
 Z=S.cancel(sum(FF.to_sympy(g)*v**h*(1+v)**k for (h,k),g in oo.items() if g))
 terms=S.Add.make_args(S.apart(Z,v))
 def J(n):
  if n==1:return S.atan(w)
  return w/(2*(n-1)*(1+w*w)**(n-1))+S.Rational(2*n-3,2*n-2)*J(n-1)
 def prim(term):
  c,r=term.as_independent(v,as_Add=False)
  p,n=r.as_base_exp()
  if r==1:return c*w
  if p==v:return c*w**(2*n+1)/(2*n+1)
  assert p==v+1 and n<0,(p,n)
  return c*J(-int(n))
 J0=sum(map(prim,terms));assert S.cancel(J0.diff(w)-Z.subs(v,w*w))==0
 wl=S.sqrt(lens[j]/(D0-lens[j]));wh=S.sqrt(lens[j+1]/(D0-lens[j+1])) if lens[j+1]<D0 else S.oo
 vv=S.factor((S.limit(J0,w,wh) if j==2 else J0.subs(w,wh))-(S.limit(J0,w,wl) if j==0 else J0.subs(w,wl)))
 vals.append(vv)
 print(j,vv,flush=True)
r=S.expand(sum(vals)).subs(S.atan(1/S.sqrt(A0)), S.pi/2-S.atan(S.sqrt(A0)))
r=S.expand(r)
print('L(a)/pi exact',r,flush=True)
print('L(2) check',S.N(S.pi*r.subs(A0,2),17),flush=True)
P0=2355*A0**4+4905*A0**3+2865*A0**2+315*A0
R0=2355*A0**S.Rational(7,2)+4120*A0**S.Rational(5,2)+1701*A0**S.Rational(3,2)-160*S.sqrt(A0)-120/S.sqrt(A0)
closed=S.Rational(256,1819125)*(R0+(P0+120*(1+1/A0))*S.atan(S.sqrt(A0))-P0*S.pi/2)
assert S.expand(r-closed)==0
assert S.expand(closed.subs(A0,2))==-S.Rational(253184,40425)*S.pi+S.Rational(365056,67375)*S.sqrt(2)+S.Rational(507392,40425)*S.atan(S.sqrt(2))
assert S.expand(closed.subs(A0,1))==S.Rational(96256,86625)-S.Rational(8704,24255)*S.pi
assert 4905-F(2355,3)==4120
assert 2865-F(4905,3)+F(2355,5)==1701
assert -160-(315-F(2865,3)+F(4905,5)-F(2355,7))==-F(1152,7)
assert -160+120-F(120,3)==-80
print('ALL POSITIVE SHAPE CLOSED ASYMPTOTIC FUNCTION CHECKED',closed,flush=True)


def vectors(e):
 u,v=(e[1],e[0],e[4]),(e[2],e[7],e[6]);k,l=e[3],e[5]
 mx,my,mz=u;nx,ny,nz=v;M,N=sum(u),sum(v);U,V=F(21,2)-M,F(21,2)-N
 I,J=5-mx,5-my;A,B=5-nx,5-ny
 f=lambda x:max(F(0),x)
 F0=(k+A-V-1+f(I+1-U),l+B-V-1+f(J+1-U))
 F1=(k+I-U-1+f(A+1-V),l+J-U-1+f(B+1-V))
 C=(k+I+A-U-V,l+J+B-U-V)
 M0=(C[0]+f(U-I-1),C[1]+f(V-B-1))
 M1=(C[0]+f(V-A-1),C[1]+f(U-J-1))
 return F0,F1,M0,M1
def hpower(e,u,v):
 k=e[3]
 return 23-2*k-2*sum(u)-2*v[1] if u[0]+u[2]<=4 else 14-2*k-2*u[1]-2*v[1]

V=[v for e in Qsym for v in vectors(e)]
mx=[max(x[j] for x in V) for j in (0,1)]
print(mx, max(hpower(e,(e[1],e[0],e[4]),(e[2],e[7],e[6])) for e in Qsym))
assert mx==[3,3]
assert max(hpower(e,(e[1],e[0],e[4]),(e[2],e[7],e[6])) for e in Qsym)==6

import sympy as S
a,t,u=S.symbols('a t u',positive=True)
P=2355*a**4+4905*a**3+2865*a**2+315*a
R=2355*t**7+4120*t**5+1701*t**3-160*t-120/t
RR=sum(c*S.gamma(S.Rational(k+1,2))*S.gamma(6-S.Rational(k+1,2))/(2*S.gamma(6)) for (k,),c in S.Poly(S.expand(t**3*R),t).terms())
R_u=S.apart(u*P.subs(a,u)/(2*(1+u)**6),u)
W=S.integrate(R_u,u)
W=W-W.subs(u,0)
assert S.cancel(W.diff(u)-R_u)==0 and W.subs(u,0)==0
assert R_u==S.Rational(2355,2)/(1+u)-3435/(1+u)**2+S.Rational(6795,2)/(1+u)**3-1200/(1+u)**4+60/(1+u)**5
def I(n):return S.gamma(S.Rational(1,2))*S.gamma(n-S.Rational(1,2))/(2*S.gamma(n))
j=0
for term in S.Add.make_args(R_u):
 c,den=term.as_independent(u,as_Add=False)
 z,n=den.as_base_exp()
 assert z==u+1 and n<0,(z,n)
 if n==-1:j-=c*S.pi*S.log(2)
 else:j-=c/(n+1)*(I(-n)-I(1))
j+=15*I(5)
C=S.simplify(64*S.pi/S.Integer(1819125)*(RR+j))
print('RR',RR,'combined',S.expand(RR+j),'mass coeff',S.expand(C),'numerical',S.N(C,20))

from fractions import Fraction as F
log2lo=2*sum(F(1,3**(2*j+1)*(2*j+1)) for j in range(3))
assert log2lo>F(52191,32*2355)
assert S.expand(C)==-S.Rational(5024,121275)*S.pi**2*S.log(2)+S.Rational(1933,67375)*S.pi**2
