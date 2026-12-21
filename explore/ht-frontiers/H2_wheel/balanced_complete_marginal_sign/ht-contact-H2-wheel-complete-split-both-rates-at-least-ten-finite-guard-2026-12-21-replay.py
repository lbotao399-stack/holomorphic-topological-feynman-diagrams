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
@lru_cache(None)
def tiny(i,j,U):
 if U>0:
  assert i+j+2-U>0
  return (F(1,i+1)+F(1,j+1))/(i+j+2-U)
 return ph(F(3),-U,True)/((i+1)*(j+1))
def same(R,T,k,l,b0):
 mx,my,mz=R;nx,ny,nz=T;U=F(21,2)-sum(R);V=F(21,2)-sum(T)
 i,j,I,J=5-mx,5-my,5-nx,5-ny
 a0=k+I-V-1;b00=l+J-V-1
 # Companion factor: retain numerator cancellation with (1-x)^-V and (1-y)^-V.
 comp=ph(hp,min(0,I-V)+min(0,J-V),True) if V>=0 else ph(1+4/b0,-V,True)
 acc=F()
 for xl,yl in product((0,1),repeat=2):
  GX=GY=F()
  if not xl and not yl:w=tiny(i,j,U)
  else:
   if U<0:w=ph(F(4),-U,True)
   else:w=F(1)
   if xl:
    e=i+1-U
    if e>0:GX=e;w*=ph(hp,e,True)/e
    else:w*=1/(-e)
   else:w/=i+1
   if yl:
    e=j+1-U
    if e>0:GY=e;w*=ph(hp,e,True)/e
    else:w*=1/(-e)
   else:w/=j+1
  zexp=sum(R)-4-GX-GY
  assert zexp>=0
  ax,bx=a0+GX,b00+GY
  assert max(ax,bx)<=2 and ax+bx<=3
  acc+= w*beta(zexp+1,6-nz,True)*ph(b0,ax+bx-5,True)
 return acc*comp
@lru_cache(None)
def shifted(i,U,b0):
 if U<0:return ph(hp+1/b0,-U,True)*ph(hp,i+1,True)/(i+1),F(0)
 e=i+1-U
 if e>0:return ph(hp,e,True)/e,F(0)
 return beta(i+1,-e,True),-e
def cross(R,T,k,l,b0):
 mx,my,mz=R;nx,ny,nz=T;U=F(21,2)-sum(R);V=F(21,2)-sum(T)
 i,j,I,J=5-mx,5-my,5-nx,5-ny
 a0=k+i+I-U-V;b00=l+j+J-U-V
 # x small, 1-y small; base S1=ab*y*(x+z/a), S2=ab*(1-x)*(1-y+(1-z)/b).
 # Extra terms cost only for positive denominator powers, bounded by 1+2/b0.
 comp=ph(hp,min(0,j-U)+min(0,I-V),True)*ph(1+2/b0,max(0,-U)+max(0,-V),True)
 ax,GX=shifted(i,U,b0);bx,GY=shifted(J,V,b0)
 assert max(a0+GX,b00+GY)<=2 and a0+b00+GX+GY<=3
 return comp*ax*bx*beta(6-mz-GX,6-nz-GY,True)*ph(b0,a0+b00+GX+GY-5,True)
def high(b0):
 b0=F(b0); out=F()
 A=(1-1/(1+b0)**2)**-7
 for e,c in rows:
  R,T=(e[1],e[0],e[4]),(e[2],e[7],e[6]);k,l=e[3],e[5]
  beta0=beta(F(3,2)+k,6-k,True)*beta(F(3,2)+l,6-l,True)
  out+=c*(1+1/b0)**(k+l)*beta0*(same(R,T,k,l,b0)+same(T,R,k,l,b0)+cross(R,T,k,l,b0)+cross(T,R,k,l,b0))
 return out*A

@lru_cache(None)
def zint(I,J,sx,sy):
 return sum(F((-1)**(i+j)*comb(I,i)*comb(J,j),(i+j+1)*(i+j+2)*sx**i*sy**j) for i in range(I+1) for j in range(J+1))
def lower(b0):
 out=F();b0=F(b0)
 S=[s for s in (2,3,4,5,6,8,10,12,16,24,32) if s<=b0]
 count=0
 for e,c in Qsym.items():
  R,T=(e[1],e[0],e[4]),(e[2],e[7],e[6]);k,l=e[3],e[5]
  for (v,w) in ((R,T),(T,R)):
   if sum(v)!=4 or w[2]!=4:continue
   mx,my,mz=v;nx,ny,nz=w
   i,j,I,J=5-mx,5-my,5-nx,5-ny
   U=F(13,2);V=F(21,2)-sum(w)
   if (k+I-V-1,l+J-V-1)!=(F(5,2),F(5,2)):continue
   count+=1
   B0=beta(j+1,U-j-1,False)*beta(i+j+2-U,U-i-1,False)
   bet=beta(F(3,2)+k,6-k,False)*beta(F(3,2)+l,6-l,False)
   TX={s:ph(b0/s,i+1-U,True)*beta(j+1,U-j-1,True)/(U-i-1) for s in S}
   TY={s:ph(b0/s,j+1-U,True)*beta(i+1,U-i-1,True)/(U-j-1) for s in S}
   C=ph(1+2/b0,-max(V,0),False)
   E=-(min(0,V).numerator//min(0,V).denominator) if V<0 else 0
   K=max(max(F(0),B0-TX[sx]-TY[sy])*zint(I+E,J+E,sx,sy) for sx in S for sy in S)
   assert c<0
   out+=-c*K*bet*C
 assert count==162
 return out
for b0 in (10,):
 U=high(b0);L=lower(b0)
 print('both rates improved guard',b0,'pos upper',float(U),'neg lower',float(L),'ratio',float(U/L) if L else 'no lower',flush=True)
 if U<L:
  assert L-U>F(1,20000)
  print('GUARD CERTIFIED',b0,U,L,flush=True)
  break

assert L-U>F(1,20000)
assert 8*F(6,5)**4*F(11,10)*F(11,10)**3<32
assert F(1,640000)*F(4,9*10**3)==F(1,1440000000)
# Machin rational pi guards used above.
def alt(lo,n):
 q=F(1,lo);z=sum((-1)**k*q**(2*k+1)/(2*k+1) for k in range(n))
 t=z+(-1)**n*q**(2*n+1)/(2*n+1)
 return min(z,t),max(z,t)
a,b=alt(5,10);c,d=alt(239,4)
assert F(314159,100000)<16*a-4*d<16*b-4*c<F(3927,1250)
