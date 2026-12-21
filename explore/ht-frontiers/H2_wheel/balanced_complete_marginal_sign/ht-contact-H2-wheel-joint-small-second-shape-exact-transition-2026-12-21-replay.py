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
from math import comb,prod

from math import prod, factorial
from collections import Counter
def betaI(m,q):return F(factorial(m-1))/prod(q+j for j in range(m))
def gh(p):
 n=int(p-F(1,2));assert n>=0 and F(n)+F(1,2)==p
 return F(factorial(2*n),4**n*factorial(n))
def betaH(p,q):return gh(p)*gh(q)/factorial(int(p+q)-1)
z0=F(); counts=Counter(); weak=F(); wc=Counter(); terms=defaultdict(F)
for e,c in Qsym.items():
 A,B=(e[1],e[0],e[4]),(e[2],e[7],e[6]);k,l=e[3],e[5]
 for R,T in ((A,B),(B,A)):
  mx,my,mz=R;nx,ny,nz=T;M,N=sum(R),sum(T)
  if k+l+M+nz!=8 or mx+my>5 or k+l>4:continue
  v=c*betaI(6-mz,F(9,2)-mx-my)*gh(F(3,2)+k)*gh(F(3,2)+l)*gh(F(9,2)-k-l)/gh(F(15,2))
  terms[mx,my,5-ny,5-nx,6-mz,F(21,2)-N]+=v
  z0+=v*betaH(F(mx)+F(3,2),F(my)+F(3,2))*betaI(6-nx,F(6-ny))*betaI(M-3,F(nz)+F(3,2))
  counts[(mx+my,c>0,v>0)]+=1
  # For alpha→0, the remaining y/alpha nested layer survives only M=4,nx=5.
  if M==4 and nx==5:
   weak+=v*betaH(F(mx)+F(3,2),F(my)+F(1,2))
   wc[(k+l,c>0)]+=1
print('joint small correction geometric/source count',counts)
print('simplex second coefficient/PI^2',z0/16)
print('weak-shape boundary value of next angular coefficient/PI^2',weak,wc)



av=S.symbols('a',positive=True)
FA=S.QQ.frac_field(av);A=FA.gens[0]
RR,u,t=ring('u,t',FA)
g=RR.zero
for (i,j,k,l,p,V),cc in terms.items():
 c=FA(cc)
 if not c:continue
 d=i+j+2-p;h=int(F(21,2)-V);assert min(d,h)>=0
 g+=c*u**d*(1-u)**h*t**(j+1)*(1-t)**(i+1)*(1-A-u*(1-t))**k*(A-u*t)**l
G1=g.compose(t,1-t)
@lru_cache(None)
def fp(n):
 return sum(F((-1)**r*comb(n,r))/(r-F(19,2)) for r in range(n+1))
def binom_int(k,j):
 return F(prod(k-i for i in range(j)),factorial(j))
@lru_cache(None)
def resnorm(m):
 return F(comb(2*m-2,m-1),2*4**(m-1))
@lru_cache(None)
def rho(p0,p1,p2):
 r0=r1=FA.zero
 # finite part of even rational integral: polynomial quotient has zero finite part.
 for a,b,e,f in ((A,1-A,p1,p2),(FA.one,A-1,p2,p1)):
  if e>=0:continue
  for j in range(-e):
   c=sum(FA(binom_int(p0,k)*binom_int(f,j-k))*(-a)**(p0-k)*b**(f-(j-k)) for k in range(min(j,p0)+1))
   m=-e-j
   z=c*FA(resnorm(m))*a**(-m)
   if a==FA.one:r0+=z
   else:r1+=z
 return r0,r1
@lru_cache(None)
def J0(n):
 o=p=FA.zero
 for k in range(n+1):
  r0,r1=rho(0,-1,9-k)
  c=FA(F((-1)**k*comb(n,k),1)/(k-F(19,2)))*2*(1-A)**(k-9)
  o+=c*A*r1;p+=c*r0
 return o,p
@lru_cache(None)
def rad(n,l):
 r0,r1=rho(1,n-l,8-n+l)
 c=2*A**(l-1)*(1-A)**-9
 return c*A*r1,c*r0
@lru_cache(None)
def tail(n,k):
 if not k:return J0(n)
 o,p=tail(n,k-1); r,s=rad(n,k)
 c=FA(F(2*k-1,2*k))
 return c*o+r/k,c*p+s/k
@lru_cache(None)
def reflect(v):
 return FA.from_sympy(FA.to_sympy(v).subs(av,1-av))
full=sum(c*FA(F(comb(2*k,k),4**k)*fp(n)) for (n,k),c in g.items())
out0=full;outA=outB=FA.zero
for (n,k),c in g.items():
 r,s=tail(n,k);out0-=c*r;outA-=c*s
for (n,k),c in G1.items():
 r,s=tail(n,k);out0-=c*reflect(r);outB-=c*reflect(s)
assert reflect(out0)==out0 and reflect(outA)==outB
DX=A*(1-A)
V0,VA,VB=(FA.to_sympy(v/DX) for v in (out0,outA,outB))
print('all ratios U_s/PI² exact coeffs 1,√a,√(1-a)',S.factor(V0),S.factor(VA),S.factor(VB),flush=True)
test=S.expand((V0+(VA+VB)/S.sqrt(2)).subs(av,S.Rational(1,2)))
assert test==(S.Rational(281620784,297972675)-S.Rational(187744862,297972675)*S.sqrt(2))

q=av
D0=S.Integer(297972675)
P0=1858080*q**6-5574240*q**5+5556159*q**4-1821918*q**3+3693060*q**2-3711141*q+2058029
R0=704375*q**3+7174215*q**2-21454335*q-2888487
assert S.cancel(V0-64*P0/(D0*q*(1-q)))==0
assert S.cancel(VA-8*R0/(D0*(1-q)))==0 and S.cancel(VB-8*R0.subs(q,1-q)/(D0*q))==0
import sympy as S
a,b,t,w,h=S.symbols('a b t w h')
P=1858080*a**6-5574240*a**5+5556159*a**4-1821918*a**3+3693060*a**2-3711141*a+2058029
R=704375*a**3+7174215*a**2-21454335*a-2888487
Pt=S.rem(P,a*a-a+t*t,a)
assert not Pt.has(a)
M=[S.Integer(2),w]
for k in range(2,10):M.append(S.expand(w*M[-1]-t*M[-2]))
T=8*Pt+704375*M[9]+7174215*M[7]-21454335*M[5]-2888487*M[3]
Tm=S.factor(T.subs(t,(w*w-1)/2))
print('pair numerator in w',Tm)
F=S.factor(8*Tm/(297972675*((w*w-1)/2)**2))
print('U_s/PI² in w',F)
G=S.cancel(F/(w-1));print('U_s scaled expanded in w-1',S.factor(G.subs(w,1+h)))
print('V midpoint',S.simplify(F.subs(w,S.sqrt(2))))
print('limit alpha small /sqrt alpha',S.limit(G,w,1,dir='+'))
import sympy as S
a,w,t,h=S.symbols('a w t h', positive=True)
D=S.Integer(297972675)
P=1858080*a**6-5574240*a**5+5556159*a**4-1821918*a**3+3693060*a**2-3711141*a+2058029
R=704375*a**3+7174215*a**2-21454335*a-2888487
assert S.expand(P.subs(a,1-a)-P)==0
J=8*P+(1-a)**S.Rational(3,2)*R.subs(a,1-a)
assert J.subs(a,0)==0 and J.diff(a).subs(a,0)==0
j=S.cancel(2*t*J.diff(a).subs(a,1-t*t)/(1-t*t))
assert S.Poly(j.as_numer_denom()[1],t).eval(1)!=0
ji=S.integrate(j,(t,0,1))
E1=S.simplify((-J.subs(a,1)+ji+sum(c/(k+S.Rational(1,2)) for (k,),c in S.Poly(R,a).terms()))/D)
assert E1==-S.Rational(264976,2027025)+S.Rational(942512,4729725)*S.log(2)
S2=S.simplify((8*S.integrate(P,(a,0,1))+2*sum(c/(k+S.Rational(5,2)) for (k,),c in S.Poly(R,a).terms()))/(2*D))
assert S2==S.Rational(7681112,16388497125)
h0=S.Rational(1233,10000);h1=S.Rational(617,5000)
P0=3716160*h**9+44593920*h**8+222969600*h**7+593881225*h**6+885683673*h**5+674953974*h**4+81699282*h**3-358139124*h**2-333373320*h+46215792
assert P0.subs(h,h0)>0 and P0.subs(h,h1)<0
assert 281620784**2>2*187744862**2
print('independent shape mass checks E1/PI²,radial/PI²:',E1,S2)
print('physical unique h root in',h0,h1,'alpha value',S.N((1-S.sqrt(1-4*(h0+h0*h0/2)**2))/2),S.N((1-S.sqrt(1-4*(h1+h1*h1/2)**2))/2))

sl=S.Rational(174393,10000000);su=S.Rational(174699,10000000)
assert sl*(1-sl)<(h0+h0*h0/2)**2
assert su*(1-su)>(h1+h1*h1/2)**2
co=P0.as_poly(h).all_coeffs();sc=[S.sign(c) for c in co if c]
assert sum(a!=b for a,b in zip(sc,sc[1:]))==2
