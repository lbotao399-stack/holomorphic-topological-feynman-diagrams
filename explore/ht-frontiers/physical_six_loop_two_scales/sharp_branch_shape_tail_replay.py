
from itertools import combinations
from fractions import Fraction as F
from math import prod
E=[(0,1),(1,2),(2,3),(0,4),(5,6),(6,7),(1,5),(3,5),(0,6),(2,6),(1,7),(4,7),(3,4)]
lam=[2000,2000,1000,1001,-1001,-2000,-2000,-1000]
N=len(E); full=(1<<N)-1
def bit(M):
 while M:
  m=M&-M;yield m.bit_length()-1;M^=m
def rank(M):
 p=list(range(8))
 def rt(i):
  while p[i]!=i:i=p[i]
  return i
 n=0
 for i in bit(M):
  a,b=map(rt,E[i])
  if a!=b:p[a]=b;n+=1
 return n
rk=[rank(m) for m in range(1<<N)]
yy=[0]*N;n=0
for T in combinations(range(N),7):
 m=sum(1<<i for i in T)
 if rk[m]!=7:continue
 n+=1
 adj=[[] for _ in range(8)]
 for i in T:
  u,v=E[i];adj[u].append((v,i));adj[v].append((u,i))
 Q=[(0,-1,-1)];seen={0}
 for v,w,i in Q:
  for k,j in adj[v]:
   if k not in seen:seen.add(k);Q.append((k,v,j))
 subtotal=lam[:]
 for v,w,i in reversed(Q[1:]):
  yy[i]=max(yy[i],abs(subtotal[v]));subtotal[w]+=subtotal[v]
Y=[F(v,1000) for v in yy]

from math import lcm,isqrt
L=lcm(*range(1,15)); assert L==360360
# Use graph automorphisms to share sector weights for (chart b, top set I).
adj=[{sum(edge)-v for edge in E if v in edge} for v in range(8)]
perms=[]
def search(a):
 i=len(a)
 if i==8:
  perms.append([E.index(tuple(sorted((a[v],a[w])))) for v,w in E]);return
 for j in range(8):
  if j not in a and len(adj[i])==len(adj[j]) and all((k in adj[i])==(v in adj[j]) for k,v in enumerate(a)):
   search(a+[j])
search([]);assert len(perms)==16
from collections import defaultdict
groups=defaultdict(int);count=0
for b in range(N):
 cb=1<<b; P=full^cb
 for I in combinations(bit(P),6):
  A=sum(1<<i for i in I);J=P^A
  if rk[A|cb]==rk[J|cb]==7:
   canon=min((g[b],sum(1<<g[i] for i in I)) for g in perms)
   groups[canon]+=prod(yy[j] for j in bit(J));count+=1
subs={}
for b,I in groups:
 if b in subs:continue
 P=full^(1<<b)
 subs[b]=[(q,list(1<<i for i in bit(q))) for q in range(1,P+1) if not q&~P]

# P gives K_ee ratio cost only for nonbridge edges of P.
cyc=[0]*(1<<N)
for P in range(1,full):
 cyc[P]=sum(1<<e for e in bit(P) if rk[P^(1<<e)]==rk[P])
assert all(cyc[full^(1<<b)]==full^(1<<b) for b in range(N))
assert all(cyc[full^(1<<b)]==full^(1<<b) for b in range(N))
B0=4**6*lcm(*range(1,29))
beta=[[N]*N for _ in range(1<<N)]
for W in range(1,1<<7):
 D=sum(1<<i for i,(u,v) in enumerate(E) if ((W>>u)^(W>>v))&1)
 Z=full^D
 for e in bit(D):
  P=Z
  while True:
   V=P|(1<<e)
   beta[V][e]=min(beta[V][e],D.bit_count()-1)
   if not P:break
   P=(P-1)&Z
cut=[[None]*N for _ in range(1<<N)]
for P in range(1,full):
 for f in bit(P):
  Q=P^(1<<f)
  R=(cyc[P]&~cyc[Q])&Q
  if R:
   q=[(e,isqrt(16*beta[Q][e])+(isqrt(16*beta[Q][e])**2!=16*beta[Q][e])) for e in bit(R)]
   assert all(1<=beta[Q][e]<N for e,v in q)
   cut[P][f]=q
  else:cut[P][f]=()
rterm=[3*rk[m]-m.bit_count() for m in range(1<<N)]
BrA=sum(1<<i for i,e in enumerate(E) if 0 in e or 7 in e)
BrB=full^(BrA|(1<<12))
assert BrA.bit_count()==BrB.bit_count()==6
assert all(g[12]==12 and sum(1<<g[i] for i in bit(BrA)) in (BrA,BrB) for g in perms)
mass=tail75=0; tail1 = defaultdict(int); maxone=0
for (b,I),cy in groups.items():
 D=[0]*(1<<N);H=D[:]; F1=[None]*(1<<N);F2=[None]*(1<<N)
 D[0]=H[0]=1;F1[0]=F2[0]=(1,)
 for P,ls in subs[b]:
  d= rterm[P]-(cyc[P]&I).bit_count(); assert d>=2
  a1=1<=(P&BrA).bit_count()<=5
  a2=1<=(P&BrB).bit_count()<=5
  k1=int(a1 and d==2); k2=int(a2 and d==2)
  out=[0]* (max(len(F1[P^e]) for e in ls)+k1)
  out2=[0]* (max(len(F2[P^e]) for e in ls)+k2)
  for e in ls:
   take=[v for f,v in cut[P][e.bit_length()-1] if I>>f&1]
   weight=prod(take);den=4**len(take)
   D[P]+=D[P^e]*weight*(2*B0//(d*den))
   H[P]+=H[P^e]*weight*(4*B0//((2*d-3)*den))
   for Fout,Fprev,A,k in ((out,F1,a1,k1),(out2,F2,a2,k2)):
    v=Fprev[P^e]
    if not A:mult=weight*(2*B0//(d*den))
    elif k:mult=weight*(B0//den)
    else:mult=weight*(2*B0//((d-2)*den))
    for j,a in enumerate(v):Fout[j+k]+=a*mult
  F1[P]=tuple(out); F2[P]=tuple(out2)
 P=full^(1<<b)
 mass+=15*cy*D[P];tail75+=15*cy*H[P]
 for Fout in (F1[P],F2[P]):
  for j,v in enumerate(Fout):
   if v:tail1[j]+=15*cy*v
scale=B0**12*1000**6
print('valid tuples',count,'automorphism orbits',len(groups))
print('mass refined covariance',F(mass,scale),float(F(mass,scale)))
print('eps^(.75) bound',F(tail75,scale),float(F(tail75,scale)))
print('eps log bound weights',[(j,float(F(z,scale))) for j,z in sorted(tail1.items())])
print('exact eps log weights',[(j,F(z,scale)) for j,z in sorted(tail1.items())])
assert max(tail1)<=5

from math import factorial
for a,k in [(33,14),(35,15),(37,16),(40,17),(42,18),(44,19),(47,20)]:
 z=F(1,8*10**k)*sum(F(v,scale)*sum(F(a**i,factorial(i)) for i in range(max(1,j))) for j,v in tail1.items())
 print('eps=1e-'+str(k),'physical bound',float(z))
 if k in (18,19,20): assert z < {18:F(3101,10**5),19:F(356,10**5),20:F(435,10**6)}[k]

