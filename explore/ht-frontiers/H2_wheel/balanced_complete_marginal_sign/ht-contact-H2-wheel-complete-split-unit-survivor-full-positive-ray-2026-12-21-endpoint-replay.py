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

from math import comb, factorial, isqrt, prod
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
@lru_cache(None)
def ph(r,e,up):
 r,e=F(r),F(e)
 assert r>0 and e.denominator in (1,2)
 if e.denominator==1:return r**int(e)
 q,q0=divmod(e.numerator,2);assert q0==1
 K=1<<40
 v=isqrt(r.numerator*K*K//r.denominator)
 return r**q*F(v+(1 if up else 0),K)
@lru_cache(None)
def gamma(p):
 p=F(p);assert p>0
 if p.denominator==1:return F(factorial(int(p)-1)),0
 k=int(p-F(1,2));assert F(k)+F(1,2)==p
 return F(factorial(2*k),4**k*factorial(k)),1
@lru_cache(None)
def beta(a,b,up):
 x,e=gamma(a);y,f=gamma(b);z,g=gamma(a+b);h=e+f-g
 assert h in (0,2)
 return x*y/z*((F(3927,1250) if up else F(314159,100000)) if h else 1)
rows=[(e,c) for e,c in Qsym.items() if c>0]
from itertools import product
hp=F(1,2)

from collections import Counter,defaultdict
def parts(e):
 u,v=(e[1],e[0],e[4]),(e[2],e[7],e[6])
 mx,my,mz=u;nx,ny,nz=v;M,N=sum(u),sum(v);f=lambda s:max(0,s)
 B=2*(10-mx-nx)
 return (2*(M+1-nx)-f(2*(M-my)-9)-f(2*(M-mz)-9),
 2*(N+1-mx)-f(2*(N-ny)-9)-f(2*(N-nz)-9),
 B-f(9-2*(mx+mz))-f(9-2*(nx+ny)),
 B-f(9-2*(mx+my))-f(9-2*(nx+nz)))
H=min(min(parts(e)) for e in Qsym)
top={e:c for e,c in Qsym.items() if min(parts(e))==H}
print('weak-edge min powers by sign', {s : sorted(Counter(min(parts(e)) for e,c in Qsym.items() if (c>0)==s).items()) for s in [0,1]})
print('weak-edge leading',H,len(top),sum(top.values()),max(top.values()),min(top.values()),Counter(parts(e) for e in top))
print('examples',list(top.items())[:10])

from math import prod,factorial
from sympy.polys.domains import QQ
rr,s=ring('s',QQ);T=s**2;B=1+T;C=rr.one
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
def Bint(a,b):
 a,b=F(a),F(b);assert a.denominator==1 and min(a,b)>0
 return F(factorial(int(a)-1))/prod(b+i for i in range(int(a)))
def Bhalf(a,b):
 a,b=F(a),F(b);assert a.denominator==b.denominator==2 and min(a,b)>0
 def gh(a):
  m=int(a-F(1,2));return F(factorial(2*m),4**m*factorial(m))
 return gh(a)*gh(b)/factorial(int(a+b)-1)

π0,π1=F(314159,100000),F(3927,1250)
@lru_cache(None)
def Ang0(k,l,up):
 A,B=Tchannel(k,l)
 P,Q=(sum(F(int(c.numerator),int(c.denominator)) for c in PP.values()) for PP in (A,B))
 val=P+Q*(π1 if (Q>=0)==up else π0)/4
 assert val>0
 return val*ph(F(2),-F(7,2),up)
def rA(k,l,r):
 return (1+2*r)**k*(1+r)**l
def remA(k,l,r,pos):
 # angle upper change for positive row or upper loss for negative row, divided by sqrt(r).
 return ((rA(k,l,r)-1)/ph(r,F(1,2),False)) if pos else (1-ph(1+r,-F(13,2),False))/ph(r,F(1,2),False)
def shapeSame(u,v):
 return True
@lru_cache(None)
def tiny(i,j,U):
 if U>0:
  assert i+j+2-U>0
  return (F(1,i+1)+F(1,j+1))/(i+j+2-U)
 return ph(F(3),-U,True)/((i+1)*(j+1))
def same(R,T,r):
 mx,my,mz=R;nx,ny,nz=T;M,N=sum(R),sum(T)
 U,V=F(21,2)-M,F(21,2)-N
 i,j,I,J=5-my,5-mz,5-ny,5-nz
 C=ph(F(1,2),min(0,I-V)+min(0,J-V),True) if V>=0 else ph(1+r,-V,True)
 out=F()
 for y,z in product((0,1),repeat=2):
  g=h=F()
  if not y and not z:b=tiny(i,j,U)
  else:
   b=F(1) if U>=0 else ph(F(4),-U,True)
   if y:
    t=i+1-U
    if t>0:g=t;b*=ph(F(1,2),t,True)/t
    else:b/=(-t)
   else:b/=i+1
   if z:
    t=j+1-U
    if t>0:h=t;b*=ph(F(1,2),t,True)/t
    else:b/=(-t)
   else:b/=j+1
  E=M+1-nx-g-h
  X=M-4-g-h
  assert min(E,X)>=0
  out+=b*beta(X+1,6-nx,True)*ph(r,E-F(1,2),True)
 return C*out
def small(i,U,r):
 if U<0:return ph(F(1,2)+r,-U,True)*F(1,(i+1)*2**(i+1)),F(0)
 e=i+1-U
 if e>0:return ph(F(1,2),e,True)/e,F(0)
 return beta(i+1,-e,True),-e
def cross(R,T,r):
 mx,my,mz=R;nx,ny,nz=T
 U,V=F(21,2)-sum(R),F(21,2)-sum(T)
 # y small, 1-z small.
 u,g=small(5-my,U,r);v,h=small(5-nz,V,r)
 C=ph(F(1,2),min(0,5-mz-U)+min(0,5-ny-V),True)*ph(1+2*r,max(0,-U)+max(0,-V),True)
 p,q=5-mx-g,5-nx-h
 E=p+q;assert min(p,q)>=0
 return C*u*v*beta(p+1,q+1,True)*ph(r,E-F(1,2),True)
def Braw(p,q):return beta(p,q,True)
def dec(A,B,U,r):
 if U<=0:return F(0)
 if A==F(1,2):
  return 4*ph(F(1,2),min(0,B-1),True)*ph(U,F(1,2),True)+2*U*ph(r,F(1,2),True)*Braw(A,B)
 return U*ph(r,F(1,2),True)*Braw(A-1,B)
def inc(A,B,i,j,U,V,r):
 if U>=0:return F(0)
 p=-U
 diff=F(1) if p==F(1,2) else p*ph(r,F(1,2),True)*ph(1+r,max(0,p-1),True)
 extra=ph(1+r,-V,True) if V<0 else 1
 return diff*extra*Braw(i+1,j+1-max(V,0))
def bulk(R,T,r,pos):
 mx,my,mz=R;nx,ny,nz=T
 U,V=F(21,2)-sum(R),F(21,2)-sum(T)
 A,B=F(mz)+F(1,2),F(nz)+F(1,2)
 C,D=F(my)+F(1,2),F(ny)+F(1,2)
 m=Braw(A,B)*Braw(C,D)
 val=F()
 if not pos:
  val+=Braw(C,D)*(dec(A,B,U,r)+dec(B,A,V,r))
  val+=Braw(A,B)*(dec(C,D,U,r)+dec(D,C,V,r))
 else:
  # Positive powers change at most Hölder difference in the entire yz shift a*x*(y+z) ≤2r.
  for (m0,n0,S0,T0) in ((R,T,U,V),(T,R,V,U)):
   if S0>=0:continue
   p=-S0
   D0=ph(F(2),F(1,2),True) if p==F(1,2) else 2*p*ph(r,F(1,2),True)*ph(1+2*r,max(0,p-1),True)
   ex=ph(1+2*r,-T0,True) if T0<0 else 1
   val+=D0*ex*Braw(6-m0[1],6-n0[1]-max(T0,0))*Braw(6-m0[2],6-n0[2]-max(T0,0))
 return m,val
def layer(R,T,r,pos):
 mx,my,mz=R;nx,ny,nz=T
 I=5-my;J=5-mz;U=F(13,2);V=F(21,2)-sum(T)
 m=beta(J+1,U-J-1,True)*beta(I+J+2-U,U-I-1,True)
 yy=beta(J+1,U-J-1,True)
 zz=beta(I+1,U-I-1,True)
 # tail with Y ≥1/(2ax) and first moment a x Y in the retained half.
 tails=2*ph(F(2),F(1,2),True)*(yy+zz)*F(2,3)
 mu_y=(ph(F(2),F(1,2),True)*yy+ph(r,F(1,2),True)/(I+2)/(J+1))*F(2,3)
 mu_z=(ph(F(2),F(1,2),True)*zz+ph(r,F(1,2),True)/(J+2)/(I+1))*F(2,3)
 if not pos:
  p=5-ny+max(F(0),-V);q=5-nz+max(F(0),-V)
  err=tails+max(p,1)*mu_y+max(q,1)*mu_z+max(V,0)*ph(r,F(1,2),True)*m
 else:
  P=F(5-ny)-max(V,0);Q=F(5-nz)-max(V,0);assert min(P,Q)>=-F(1,2)
  # Compare both companion factors with 1 using first derivative on [0,1/2], retaining only upwards errors.
  gy=max(0,-P)*ph(F(1,2),min(F(0),P-1),True)
  gz=max(0,-Q)*ph(F(1,2),min(F(0),Q-1),True)
  G=ph(F(1,2),min(F(0),P)+min(F(0),Q),True)
  pospow=max(0,-V)
  err=ph(1+r,pospow,True)*(gy*ph(F(1,2),min(F(0),Q),True)*mu_y+gz*mu_z)
  err+=G*pospow*ph(r,F(1,2),True)*ph(1+r,max(F(0),pospow-1),True)*m
 return m,err
def calc(r):
 r=F(r);st=Counter()
 for e,c in Qsym.items():
  R,T=(e[1],e[0],e[4]),(e[2],e[7],e[6]);k,l=e[3],e[5]
  if e in top:
   isbulk=R[0]==T[0]==5
   if isbulk:m,d=bulk(R,T,r,c>0);extra=0
   else:
    if not (sum(R)==4 and T[0]==5):R,T=T,R
    assert sum(R)==4 and T[0]==5
    m,d=layer(R,T,r,c>0)
    extra=(same(T,R,r)+cross(R,T,r)+cross(T,R,r)) if c>0 else 0
   ang=Ang0(k,l,True);g=rA(k,l,r) if c>0 else 1
   st['leading bulk' if isbulk else 'leading layer']+=abs(c)*ang*(m*remA(k,l,r,c>0)+g*(d+extra))
  elif c>0:
   st['all nonleading positive']+=c*Ang0(k,l,True)*rA(k,l,r)*(same(R,T,r)+same(T,R,r)+cross(R,T,r)+cross(T,R,r))
 return st

r=F(1,380)
st=calc(r);v=sum(st.values())*ph(r,F(1,2),True)
P0=sum((157500,683385,1172139,994426,422018,77773,3159))
Q0=sum((52500,35295,5798,-1053))
D0=-P0+3*16*Q0*π1/4
D1=-68+84*π1/4
assert max(D0,D1)<0
W=π0**2*ph(F(2),-F(5,2),False)*D0/180180+128*π0*ph(F(2),-F(1,2),False)*D1/19845
assert W<-F(239,1000) and v<F(23,100)
assert W+v<-F(9,1000)
print('weak endpoint finite guard 1/380 exact',W,v,W+v,flush=True)

def Alt(inv,N):
 x=F(1,inv);v=sum((-1)**j*x**(2*j+1)/F(2*j+1) for j in range(N))
 w=v+(-1)**N*x**(2*N+1)/F(2*N+1)
 return min(v,w),max(v,w)
p,q=Alt(5,10);s,t=Alt(239,6)
assert F(314159,100000)<16*p-4*t<16*q-4*s<F(3927,1250)
