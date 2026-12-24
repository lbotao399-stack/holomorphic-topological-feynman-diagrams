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

from math import comb,prod,factorial
from collections import Counter,defaultdict
from functools import lru_cache
@lru_cache(None)
def gh(q):
 q=F(q);assert q.denominator==2
 if q==F(1,2): return F(1)
 return (q-1)*gh(q-1) if q>F(1,2) else gh(q+1)/q
def bh(a,b):
 assert (a+b).denominator==1
 return gh(a)*gh(b)/factorial(int(a+b)-1) if a+b>0 else F(0)
def bi(k,a):return F(factorial(k-1))/prod(a+n for n in range(k))
FF=S.QQ
RR,X,Z,Y,W=ring('X,Z,Y,W',FF)
uu=X+Z;vv=Y+W;AA=X+Y;BB=Z+W;ALL=uu+vv
out=RR.zero;counts=Counter()
@lru_cache(None)
def pp(i,j,I,J,M,N):
 return X**i*Z**j*Y**I*W**J*uu**M*vv**N
for e,c in Qsym.items():
 (mx,my,mz),(nx,ny,nz)=(e[1],e[0],e[4]),(e[2],e[7],e[6])
 k,l=e[3],e[5];E=7-k-my-ny
 if E<2:continue
 assert E<=3
 M,N=mx+my+mz,nx+ny+nz
 U,V=F(21,2)-M,F(21,2)-N
 A,B=F(mx+mz)-F(9,2),F(nx+nz)-F(9,2)
 i,j,I,J=5-mx,5-mz,5-nx,5-nz
 base=c*bi(6-k,F(k)+F(3,2))*bi(6-l,F(l)+F(3,2))
 if E==2:
  y=bh(A,B); counts[(E,bool(y))]+=1
  if y:out+=FF(base*y)*pp(i,j,I,J,M,N)*ALL**(26-(25-k))
 else:
  assert min(A,B)>0
  counts[(E,True)]+=1
  Cang=F(2,15)*(F(3,2)+k)*(F(3,2)+l)
  T=FF(F(k+l)-F(9,2))*AA-FF(F(k)+F(3,2))*ALL+FF(Cang)*BB
  out+=FF(base*bh(A,B))*pp(i,j,I,J,M,N)*T*BB*ALL**k
  if U:out-=FF(base*U*bh(A-1,B))*pp(i+1,j+1,I,J,M-1,N)*ALL**(1+k)
  if V:out-=FF(base*V*bh(A,B-1))*pp(i,j,I+1,J+1,M,N-1)*ALL**(1+k)
assert all(sum(e)==26 for e in out)
A0=0;B0=0
while True:
 q,r=out.div(uu)
 if r:break
 A0+=1;out=q
while True:
 q,r=out.div(vv)
 if r:break
 B0+=1;out=q
print('strong third term raw counts',counts,'radial powers factored',A0,B0,'reduced polynomial support',len(out),flush=True)
print('third term floor beta powers',min(e[1]+e[3] for e in out), 'min u/v exponents',min(e[0]+e[1] for e in out),min(e[2]+e[3] for e in out),flush=True)

zvar,rvar,qvar=S.symbols('z w q',positive=True)
K=S.QQ.frac_field(zvar);z=K.gens[0];xi=1-z*z
rT,tT=ring('t',K)
@lru_cache(None)
def ang(i,j):
 q=tT**j*(1-tT)**i;L=xi*tT+z*z
 p,r=q.div(L**2)
 assert all(k<=1 for (k,) in r)
 b=r.get((1,),K.zero)/xi;a=r.get((0,),K.zero)-b*z*z
 return sum(c/(k+1) for (k,),c in p.items())+a/(z*z),-2*b/xi
@lru_cache(None)
def T(n):
 if n==1:return 0,S.Integer(1)
 p,q=T(n-1)
 return S.Rational(1,2*(n-1))/(1+rvar*rvar)**(n-1)+S.Rational(2*n-3,2*n-2)*p,S.Rational(2*n-3,2*n-2)*q
@lru_cache(None)
def radp(s):
 m=F(s);a=int(m+F(1,2));b=int(F(3,2)-m)
 assert a>=0 and F(a)==m+F(1,2)
 rat=S.apart(qvar**a*(1+qvar)**b,qvar)
 R=C=S.Integer(0)
 for g in S.Add.make_args(rat):
  c,v=g.as_independent(qvar,as_Add=False); p,n=v.as_base_exp()
  if v==1:R+=c
  elif p==qvar and n>=0:R+=c*(rvar*rvar)**n/(2*n+1)
  else:
   assert p==qvar+1 and n<0
   r,c0=T(-int(n));R+=c*r;C+=c*c0
 return K.from_sympy(S.cancel(R.subs(rvar*rvar,(1-zvar*zvar)/(zvar*zvar)))),K.from_sympy(C)
G=[K.zero]*4
for (i,j,k,l),c in out.items():
 A,B=ang(i,j)
 R=C=K.zero
 for n in range(k+1):
  p,q=radp(F(i+j+l)-F(7,2)+n)
  v=(-1)**n*comb(k,n)*xi**(-l-n)
  R+=v*p;C+=v*q
 R*=4*z**(2*l)
 C*=4*z**(2*l+1)
 c=K(c)/8
 G[0]+=c*R*A
 G[1]+=c*R*B
 G[2]+=c*C*A
 G[3]+=c*C*B
gs=[K.to_sympy(g) for g in G]
for u,g in enumerate(gs):
 print('third integrated rational/log-angle channel',u,S.factor(g.as_numer_denom()[1]),len(S.Poly(g.as_numer_denom()[0],zvar).terms()),flush=True)
print('GS',gs,flush=True)

x=S.symbols('x')
zsub=(1-x*x)/(1+x*x)
jac=4*x/(1+x*x)**2
sinn=2*x/(1+x*x)
# C2/pi = int R0 +R1*L + R2*atan(x) +R3*log(cos)*atan(x)
RR=[S.cancel(jac*sinn*gs[0].subs(zvar,zsub)),S.cancel(jac*sinn*gs[1].subs(zvar,zsub)),
 S.cancel(2*jac*gs[2].subs(zvar,zsub)),S.cancel(2*jac*gs[3].subs(zvar,zsub))]

from functools import lru_cache
@lru_cache(None)
def ImT(m):
 if m==1:return S.Integer(0),S.Integer(1)
 u,c=ImT(m-1)
 return x/(2*(m-1)*(1+x*x)**(m-1))+S.Rational(2*m-3,2*m-2)*u,S.Rational(2*m-3,2*m-2)*c
def herm(R0):
 ap=S.apart(R0,x)
 P=S.Integer(0)
 C=[S.Integer(0) for j in range(4)] # x^-1, (1+x²)^-1, x/(1+x²), (x+1)^-1.
 for g in S.Add.make_args(ap):
  n,d=S.fraction(g)
  fac=S.factor_list(d,x)
  if not fac[1]:
   P+=S.integrate(g,x);continue
  assert len(fac[1])==1,(g,fac)
  p,q=fac[1][0];n=S.Poly(n/fac[0],x)
  if p in (x,x+1):
   assert n.degree()==0
   h=n.nth(0)
   if q==1:C[0 if p==x else 3]+=h
   else:P+=h*p**(1-q)/(1-q)
  else:
   assert p==x*x+1 and n.degree()<=1,(p,n)
   a,b=n.nth(0),n.nth(1)
   t,s=ImT(q)
   P+=a*t;C[1]+=a*s
   if q==1:C[2]+=b
   else:P+=b*(1+x*x)**(1-q)/(2*(1-q))
 P=S.cancel(P-P.subs(x,1))
 Rr=C[0]/x+(C[1]+C[2]*x)/(1+x*x)+C[3]/(1+x)
 assert S.cancel(R0-S.diff(P,x)-Rr)==0
 return P,C
L=S.log(1-x*x)-S.log(1+x*x)
At=S.atan(x)
P3,C3=herm(RR[3]);assert C3==[0,0,0,0]
R1=S.cancel(RR[1]-P3*At.diff(x));R2=S.cancel(RR[2]-P3*L.diff(x))
P1,C1=herm(R1);P2,C2=herm(R2)
assert P3.subs(x,-x)==P3 and P2.subs(x,-x)==P2
assert S.cancel(P1.subs(x,-x)+P1).free_symbols==set()
assert C1[0]==C1[2]==C1[3]==C2[1]==C2[3]==0
F0,C0=herm(S.cancel(RR[0]-P1*L.diff(x)-P2*At.diff(x)))
print('simple coefficient arrays',C0,C1,C2,flush=True)
# The normalized primitives vanish at 1. At zero, products P3LA, P2A, P1L have zero finite part by parity.
# Rational primitive finite part can have constant from high poles away from x=0.
B0=S.series(F0,x,0,1).removeO().coeff(x,0)
X0=-B0;Xpi=C0[1]/4;Xlog=C0[3]
Xpilog=-C1[1]/4-C2[2]/8
XG=C2[0]+C2[2]/2
V=X0+S.pi*Xpi+Xlog*S.log(2)+S.pi*S.log(2)*Xpilog+S.Catalan*XG
print('third strong coefficient /PI exact',V,flush=True)
print('C2/PI²',S.N(V/S.pi,20),flush=True)

assert XG==0 and X0==0 and Xlog==0
assert Xpi==-S.Rational(257185088,468242775)
assert Xpilog==S.Rational(24736384,31216185)
pL=2*sum(F(1,(2*j+1)*3**(2*j+1)) for j in range(12))
pH=pL+F(18,8*25*3**25)
assert S.Rational(4240191378860772211,2438365549184157745152000)<Xpi+Xpilog*pL
assert Xpi+Xpilog*pH<S.Rational(34026799993382059597,2438365549184157745152000)
