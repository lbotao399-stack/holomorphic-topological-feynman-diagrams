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
 assert (r>0 or (r==0 and e>0)) and e.denominator in (1,2)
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
def same(R,T,k,l,a,b):
 mx,my,mz=R;nx,ny,nz=T;U=F(21,2)-sum(R);V=F(21,2)-sum(T)
 i,j,I,J=5-mx,5-my,5-nx,5-ny
 a0=k+I-V-1;b00=l+J-V-1
 # Companion factor: retain numerator cancellation with (1-x)^-V and (1-y)^-V.
 comp=ph(hp,min(0,I-V)+min(0,J-V),True) if V>=0 else ph(1+1/a+1/b,-V,True)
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
  acc+= w*beta(zexp+1,6-nz,True)*ph(a,ax-F(5,2),True)*ph(b,bx-F(5,2),True)
 return acc*comp
@lru_cache(None)
def shifted(i,U,b0):
 if U<0:return ph(hp+1/b0,-U,True)*ph(hp,i+1,True)/(i+1),F(0)
 e=i+1-U
 if e>0:return ph(hp,e,True)/e,F(0)
 return beta(i+1,-e,True),-e
def cross(R,T,k,l,a,b):
 mx,my,mz=R;nx,ny,nz=T;U=F(21,2)-sum(R);V=F(21,2)-sum(T)
 i,j,I,J=5-mx,5-my,5-nx,5-ny
 a0=k+i+I-U-V;b00=l+j+J-U-V
 # x small, 1-y small; base S1=ab*y*(x+z/a), S2=ab*(1-x)*(1-y+(1-z)/b).
 # Extra terms cost only for positive denominator powers, bounded by 1+2/b0.
 comp=ph(hp,min(0,j-U)+min(0,I-V),True)*ph(1+2/b,max(0,-U),True)*ph(1+2/a,max(0,-V),True)
 ax,GX=shifted(i,U,a);bx,GY=shifted(J,V,b)
 assert max(a0+GX,b00+GY)<=2 and a0+b00+GX+GY<=3
 return comp*ax*bx*beta(6-mz-GX,6-nz-GY,True)*ph(a,a0+GX-F(5,2),True)*ph(b,b00+GY-F(5,2),True)
def high(a,b):
 a,b=F(a),F(b); out=F()
 A=(1-1/((1+a)*(1+b)))**-7
 for e,c in rows:
  R,T=(e[1],e[0],e[4]),(e[2],e[7],e[6]);k,l=e[3],e[5]
  beta0=beta(F(3,2)+k,6-k,True)*beta(F(3,2)+l,6-l,True)
  out+=c*(1+1/a)**k*(1+1/b)**l*beta0*(same(R,T,k,l,a,b)+same(T,R,k,l,a,b)+cross(R,T,k,l,a,b)+cross(T,R,k,l,a,b))
 return out*A

@lru_cache(None)
def zint(I,J,sx,sy):
 return sum(F((-1)**(i+j)*comb(I,i)*comb(J,j),(i+j+1)*(i+j+2)*sx**i*sy**j) for i in range(I+1) for j in range(J+1))

@lru_cache(None)
def medpartial(p,q,r):
 # Exact lower for incomplete Beta after t=U/(1+U); integrate t power analytically.
 x=r/(1+r); n=16
 return sum(ph(1-x*F(i+1 if q>=1 else i,n),q-1,False)*
  (ph(x*F(i+1,n),p,False)-(ph(x*F(i,n),p,True) if i else 0))/p for i in range(n))
def medlower(a,b):
 out=F();a,b=F(a),F(b)
 S=[2,3,4,5,6,8,10,12,16,24,32]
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
   bx=beta(j+1,U-j-1,False);by=beta(i+1,U-i-1,False)
   P0=bx*beta(i+j+2-U,U-i-1,False)
   bet=beta(F(3,2)+k,6-k,False)*beta(F(3,2)+l,6-l,False)
   TX={s:ph(a/s,i+1-U,True)*beta(j+1,U-j-1,True)/(U-i-1) for s in S}
   TY={s:ph(b/s,j+1-U,True)*beta(i+1,U-i-1,True)/(U-j-1) for s in S}
   IX={s:bx*medpartial(i+j+2-U,U-i-1,a/s) for s in S}
   IY={s:by*medpartial(i+j+2-U,U-j-1,b/s) for s in S}
   C=ph(1+1/a+1/b,-max(V,0),False)
   E=-(min(0,V).numerator//min(0,V).denominator) if V<0 else 0
   K=max(max(F(0),P0-TX[sx]-TY[sy],IX[sx]-TY[sy],IY[sy]-TX[sx])*zint(I+E,J+E,sx,sy) for sx in S for sy in S)
   assert c<0
   out+=-c*K*bet*C
 assert count==162
 return out
@lru_cache(None)
def geoint(A,B,d):
 N=48;w=1-2*d
 return sum(ph(1-d-w*F(j+1 if B>1 else j,N),B-1,False)*
  (ph(d+w*F(j+1,N),A,False)-ph(d+w*F(j,N),A,True))/A for j in range(N))
types=set()
for e,c in Qsym.items():
 R,T=(e[1],e[0],e[4]),(e[2],e[7],e[6]);k=e[3]
 if k+R[1]+T[1]==4 and min(R[0]+R[2],T[0]+T[2])>=5:
  A=F(R[0]+R[2])-F(9,2);B=F(T[0]+T[2])-F(9,2)
  C=F(21)-sum(R)-sum(T)
  # sharper than universal if both are inverse powers.
  C=max(F(0),F(21,2)-sum(R))+max(F(0),F(21,2)-sum(T))
  types.add((A,B,C,k))
print('true limiting y bulk types',len(types),flush=True)
def retained(bmin):
 bmin=F(bmin)
 ds=[F(1,m) for m in (4,6,8,12,16,24,32,48,64,96,128)]
 return min(max(geoint(a,b,d)/beta(a,b,True)*ph(1+1/(bmin*d),-C,False)*(1+1/bmin)**(-k) for d in ds) for a,b,C,k in types)

def single(j,p,A):
 e=j+1-p
 if p<0:return ph(hp+A,-p,True)*ph(hp,j+1,True)/(j+1),F(0)
 if e>0:return ph(hp,e,True)/e,F(0)
 assert e<0
 return beta(j+1,-e,True),-e
def shape(i,I,j,J,p,q,ex,A):
 def zhalf(i,I,j,J,p,q):
  z,g=single(j,p,A)
  assert min(i-g,ex-g)>=0
  comp=ph(hp,min(0,J-q),True) if q>=0 else ph(1+A,-q,True)
  return z*comp*ph(A,ex-g,True)*beta(i-g+1,I+1,True)
 return zhalf(i,I,j,J,p,q)+zhalf(I,i,J,j,q,p)
def yup(R,T,k,l,B0,A):
 mx,my,mz=R;nx,ny,nz=T;M,N=sum(R),sum(T)
 U=F(21,2)-M;V=F(21,2)-N
 i,j=5-mx,5-my;I,J=5-nx,5-ny
 comp=ph(hp,min(0,J-V),True) if V>=0 else ph(1+1/B0,-V,True)
 if mx+mz>=5:
  e=j+1-U;assert e>0
  V0=ph(hp,e,True)/e if U>=0 else ph(hp+1/B0,-U,True)*F(1,2**(j+1)*(j+1))
  V0*=shape(i,I,5-mz,5-nz,U,V,i+I,A)
  E=7-k-my-ny
 else:
  V0=beta(j+1,U-j-1,True)*shape(F(mz)+hp,I,F(mx)+hp,5-nz,6-my,V,F(mz)+hp+I,A)
  E=F(23,2)-k-M-ny
 assert E<=2
 return V0*comp*ph(B0,E-F(5,2),True)
def weakupper(B0,A):
 B0,A=F(B0),F(A)
 out=F()
 fac=(1-1/(1+B0))**-7
 for e,c in rows:
  R,T=(e[1],e[0],e[4]),(e[2],e[7],e[6]);k,l=e[3],e[5]
  b=beta(F(3,2)+k,6-k,True)*beta(F(3,2)+l,6-l,True)
  out+=c*b*(1+A)**k*(1+1/B0)**l*(yup(R,T,k,l,B0,A)+yup(T,R,k,l,B0,A))
 return out*fac
@lru_cache(None)
def partial(p,q,r):
 x=r/(1+r); n=24
 return sum(ph(1-x*F(i+1 if q>=1 else i,n),q-1,False)*
  (ph(x*F(i+1,n),p,False)-(ph(x*F(i,n),p,True) if i else 0))/p for i in range(n))
@lru_cache(None)
def xint(I,J,Z,Y,X):
 return sum(F((-1)**(i+j)*comb(I,i)*comb(J,j),i+j+1)*Z**i*Y**j*X**(i+j+1) for i in range(I+1) for j in range(J+1))
def weaklower(B0,A):
 B0,A=F(B0),F(A)
 ans=F(); n=0
 Rz=[F(1,2),F(1),F(2),F(4),F(8),F(16),F(32),F(64),F(128)]
 Ry=[F(1),F(2),F(4),F(8),F(16),F(32), F(64)]
 for e,c in Qsym.items():
  R,T=(e[1],e[0],e[4]),(e[2],e[7],e[6]);k,l=e[3],e[5]
  for (v,w) in ((R,T),(T,R)):
   mx,my,mz=v;nx,ny,nz=w;M,N=sum(v),sum(w)
   if M!=4 or nx!=5 or k+ny!=5:continue
   n+=1;assert c<0
   V=F(21,2)-N
   iy=5-ny;iz=5-nz
   neg=max(0,-V);E=(neg.numerator+neg.denominator-1)//neg.denominator
   geom=F()
   for z0 in Rz:
    Z= A*z0
    x0=min(F(1),1/(2*Z))
    zweight=partial(F(mx)+F(3,2),F(mz)+hp,z0)
    for y0 in Ry:
     Y=A*z0/(1+z0)*y0/B0
     xmax=min(x0,1/(2*Y))
     yweight=partial(6-my,F(my)+hp,y0)
     geom=max(geom,zweight*yweight*xint(iz+E,iy+E,Z,Y,xmax))
   ang=beta(F(3,2)+k,6-k,False)*beta(F(3,2)+l,6-l,False)*(B0/(1+B0))**k
   ans+=-c*geom*ang*ph(1+A+A/B0,-max(V,0),False)
 assert n==90
 return ans


weak_cases=((0,F(1,64),56),(F(1,64),F(1,32),48),(F(1,32),F(1,16),48),(F(1,16),F(1,8),56),(F(1,8),F(1,4),64),(F(1,4),F(1,2),80),(F(1,2),F(5,8),85),(F(5,8),F(3,4),90),(F(3,4),F(7,8),100),(F(7,8),1,100))
medium_cases=((1,F(5,4),100),(F(5,4),F(3,2),100),(F(3,2),2,100),(2,3,100),(3,4,100),(4,5,80),(5,6,60),(6,7,40),(7,8,30),(8,9,20),(9,10,14))
assert all(B==c for (a,B,b),(c,D,d) in zip(weak_cases+medium_cases,(weak_cases+medium_cases)[1:]))
assert weak_cases[0][0]==0 and medium_cases[-1][1]==10
assert max(b for a,A,b in weak_cases+medium_cases)==100
for a,A,b in weak_cases:
 U=weakupper(b,A)
 L=weaklower(b,A)+(retained(b)*ph(a*b,F(1,2),False)/(25 if a>=F(1,2) else 32) if a else 0)
 assert L-U>F(1,20000),(a,A,b,L,U)
 print('WEAK SURVIVOR CERTIFIED',a,A,b,float(L-U),flush=True)
for a,A,b in medium_cases:
 U=high(a,b)
 L=medlower(a,b)+retained(b)*ph(F(b),F(1,2),False)/((25 if A<=F(3,2) else 32)*A*A)
 assert L-U>F(1,20000),(a,A,b,L,U)
 print('REGULAR SURVIVOR CERTIFIED',a,A,b,float(L-U),flush=True)
assert medlower(10,10)-high(10,10)>F(1,20000)
print('ALL SURVIVORS for b≥100 exact guard certified',flush=True)
import sympy as S
from math import comb
t=S.symbols('t');a=t*t
P=2355*a**4+4905*a**3+2865*a**2+315*a
R=2355*t**6+4120*t**4+1701*t*t-160-120/(t*t)
L=314159*S.Rational(1,100000);H=3927*S.Rational(1,1250)
K=P+120*(1+1/a)
def bern(p,x,y):
 q=S.Poly(p.as_expr().subs(t,x+(y-x)*t),t);n=q.degree()
 return max(sum(q.nth(j)*S.Rational(comb(k,j),comb(n,j)) for j in range(k+1)) for k in range(n+1))
lower=S.Rational(72)
z1=sum(S.Rational((-1)**k,2*k+1)*t**(2*k+1) for k in range(13))
p1=S.Poly(S.cancel(R+K*z1/t-P*L/(2*t)+lower),t)
z2=H/4+sum(S.Rational((-1)**k,2*k+1)*((t-1)/(t+1))**(2*k+1) for k in range(12))
p2=S.Poly(S.cancel((R+K*z2/t-P*L/(2*t)+lower)*t**3*(1+t)**23),t)
for q,x,y in ((p1,0,S.Rational(1,2)),(p2,S.Rational(1,2),1)):
 n=8
 H0=max(bern(q,x+(y-x)*S.Rational(j,n),x+(y-x)*S.Rational(j+1,n)) for j in range(n))
 print('cubic leading uniform bound poly max',float(H0),flush=True)
 assert H0<0
assert 256*L*lower/1819125>S.Rational(1,32)

a=1/t**2;P=2355*a**4+4905*a**3+2865*a**2+315*a
R=2355*t**-6+4120*t**-4+1701*t**-2-160-120*t*t
K=P+120*(1+t*t)
z1=sum(S.Rational((-1)**k,2*k+1)*t**(2*k+1) for k in range(14)) # lower, last term negative
P1=S.Poly(S.cancel(R+60*H*(1+t*t)*t-K*t*z1+lower),t)
z2=L/4+sum(S.Rational((-1)**k,2*k+1)*((t-1)/(t+1))**(2*k+1) for k in range(13)) # q negative, last term negative
P2=S.Poly(S.cancel((R+60*H*(1+t*t)*t-K*t*z2+lower)*t**7*(1+t)**25),t)
for q,x,y in ((P1,0,S.Rational(1,2)),(P2,S.Rational(1,2),1)):
 n=8
 H0=max(bern(q,x+(y-x)*S.Rational(j,n),x+(y-x)*S.Rational(j+1,n)) for j in range(n))
 print('cubic leading uniform bound large shape poly max',float(H0),flush=True)
 assert H0<0
import sympy as S
from math import comb
t=S.symbols('t');a=t*t
P=2355*a**4+4905*a**3+2865*a**2+315*a
R=2355*t**6+4120*t**4+1701*t*t-160-120/(t*t)
L=314159*S.Rational(1,100000);H=3927*S.Rational(1,1250)
K=P+120*(1+1/a)
def bern(p,x,y):
 q=S.Poly(p.as_expr().subs(t,x+(y-x)*t),t);n=q.degree()
 return max(sum(q.nth(j)*S.Rational(comb(k,j),comb(n,j)) for j in range(k+1)) for k in range(n+1))

lower=S.Rational(92)
for a0,a1,N0 in ((S.Rational(7,10),1,12),(1,S.Rational(5,4),13)):
 z=H/4+sum(S.Rational((-1)**k,2*k+1)*((t-1)/(t+1))**(2*k+1) for k in range(N0))
 # N0=12: q negative, final k odd => upper; N0=13: q positive, final k even => upper.
 q=S.Poly(S.cancel((R+K*z/t-P*L/(2*t)+lower)*t**3*(1+t)**(2*N0-1)),t)
 n=10
 m=max(bern(q,a0+(a1-a0)*S.Rational(j,n),a0+(a1-a0)*S.Rational(j+1,n)) for j in range(n))
 print('middle survivor sharpened L',a0,a1,float(m),flush=True)
 assert m<0
assert 256*L*lower/1819125>S.Rational(1,25)

assert F(1,163840000)*(F(2,3)*F(2,3)+F(1,2)*F(2,3))/1000==F(7,1474560000000)
