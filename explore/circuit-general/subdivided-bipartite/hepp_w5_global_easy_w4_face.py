from collections import Counter
from itertools import combinations
from math import factorial,prod
from fractions import Fraction as F
from functools import lru_cache
import sys
import sympy as S
import numpy as np
import odd_three_point as otp
E0=[(0,1),(0,2),(0,3),(0,4),(0,5),(1,2),(2,3),(3,4),(4,5),(5,6),(6,1)]
f=int(sys.argv[1]) if len(sys.argv)>1 else 0
assert f in (6,7)
r,s=E0[f]
E=[tuple(r if v==s else v for v in edge) for i,edge in enumerate(E0) if i!=f]
ax=2-(f<2);N=10;allx=tuple(range(N));ix=tuple(e for e in allx if e!=ax)
VV=sorted({v for edge in E for v in edge});B=S.Matrix([[int(v==a)-int(v==b) for a,b in E] for v in VV[1:]])
orig=[-3,2,0,1,-2,0,1]
org=[(x+int(i==0),int(i==3)-int(i==0)) for i,x in enumerate(orig)]
org[r]=tuple(a+b for a,b in zip(org[r],org[s]))
src=S.Matrix([org[v] for v in VV[1:]])
BD=5;WB={i:1<<(BD*j) for j,i in enumerate(ix)};WB[ax]=0;HM=1<<(BD*9)
@lru_cache(None)
def dd(mat):
 a=[list(r) for r in mat];d=1;sg=1
 for j in range(len(a)-1):
  z=next((k for k in range(j,len(a)) if a[k][j]),None)
  if z is None:return 0
  if z!=j:a[j],a[z]=a[z],a[j];sg=-sg
  p=a[j][j]
  for k in range(j+1,len(a)):
   for l in range(j+1,len(a)):a[k][l]=(p*a[k][l]-a[k][j]*a[j][l])//d
   a[k][j]=0
  d=p
 return sg*a[-1][-1]
def d(M):return dd(tuple(tuple(int(a) for a in x) for x in M.tolist()))
TR=B.rref()[1];CA=[]
for i in allx:
 if i in TR:continue
 row=[0]*N;row[i]=1
 for j,x in zip(TR,-B[:,TR].inv()*B[:,i]):row[j]=int(x)
 CA.append(row)
C=S.Matrix(CA)
def cd(e):return d(C[:,e])
@lru_cache(None)
def num(a,b):
 R={}
 for p in combinations(allx,4):
  c=cd((*p,a))*cd((*p,b))
  if c:R[sum(WB[i] for i in p)]=c
 return R
Y=[{} for e in allx];U={}
for t in combinations(allx,5):
 T=B[:,t]
 if not d(T):continue
 mask=sum(WB[i] for i in allx if i not in t)
 U[mask]=1
 for i,v in zip(t,(T.inv()*src).tolist()):
  for j,a in enumerate(v):
   if a:Y[i][mask+j*HM]=int(a)
def acc(A,B,s=1):
 for k,w in B.items():A[k]=A.get(k,0)+s*w
def mul(A,B):
 out={}
 for i,x in A.items():
  for j,y in B.items():
   k=i+j;out[k]=out.get(k,0)+x*y
 return {k:v for k,v in out.items() if v}
blocks=[]
def chunks(P):
 U=[[] for _ in range(8)]
 for z,c in P.items():
  h=z>>(8*BD)&31
  k=sum((z>>(j*BD)&31)*8**j for j in range(8))
  assert z>>(9*BD)==0
  U[h].append((k,c))
 return U
for A in combinations(ix,4):
 H=tuple(i for i in ix if i not in A)
 k=cd((ax,*A))*cd(H)*(-1)**sum(i>j for i in A for j in H)
 if not k:continue
 a,b,c,d_0=A
 P=mul(num(a,b),num(c,d_0))
 acc(P,mul(num(a,c),num(b,d_0)))
 acc(P,mul(num(a,d_0),num(b,c)))
 P={k0:v for k0,v in P.items() if v}
 if not P: continue
 Q={0:1}
 for i in sorted(H,key=lambda e:len(Y[e])):
  if not Q:break
  Q=mul(Q,Y[i])
 R={}
 for e,w in Q.items():
  ep,ed=divmod(e,HM)
  R[ed]=R.get(ed,0)+w*(60//(ep+1))
 R={k0:v for k0,v in R.items() if v}
 if not R:continue
 for j in range(9):
  assert max(e>>(BD*j)&31 for e in P)+max(e>>(BD*j)&31 for e in R)<8
 bd=abs(k)*sum(map(abs,P.values()))*sum(map(abs,R.values()))
 R0=chunks(R)
 blocks.append((int(k),chunks(P),[(np.array([x for x,y in a],dtype=np.int64),np.array([y for x,y in a],dtype=np.int64)) for a in R0],bd))
 print('generating face block',f,A,len(P),len(R),flush=True)
assert sum(t[-1] for t in blocks)<2**63
def reductions():
 F=[(tuple(sorted(e)),i,int(i==ax)) for i,e in enumerate(E)]
 rec=[]
 while len(F)>1:
  C0=Counter(e for e,i,r in F)
  pp=next((e for e,c in C0.items() if c>1),None)
  if pp:
   a,b=[x for x in F if x[0]==pp][:2]
   kind=0
   offset=(a[2]==b[2]==0)
  else:
   C0=Counter(v for e,i,r in F for v in e)
   v=next((v for v,m in C0.items() if m==2),None)
   if v is None:break
   a,b=(x for x in F if v in x[0])
   pp=tuple(sorted((set(a[0])|set(b[0]))-{v}))
   kind=1
   offset=(a[2]==b[2]==1)
  rec.append((a[1],b[1],kind,int(offset)))
  F.remove(a);F.remove(b);F.append((pp,N+len(rec)-1,a[2]^b[2]^(1-kind)))
 return tuple(rec),F
RED,RS=reductions()
assert sum(r[-1] for r in RED)==0 and len(RS)==8 and all(e[2]==0 for e in RS)
rows,direct=otp.terminal_order([e for e,i,r in RS])
from itertools import permutations
perms=list(permutations(range(3)))
ps=list(combinations(range(3),2))
can=[]
for w in perms:
 Q=tuple(direct[ps.index(tuple(sorted((w[i],w[j]))))] for i,j in ps)
 R=tuple(tuple(r[j] for j in w) for r in rows)
 can.append((Q,R))
@lru_cache(None)
def g(a):
 assert a>0
 if a%2==0:return F(factorial(a//2-1))
 j=(a-1)//2
 return F(factorial(2*j),4**j*factorial(j))
@lru_cache(None)
def beta(a,b):return g(a)*g(b)/g(a+b)
def un(e):
 out=[]
 for j in range(8):
  e,r=divmod(e,8);out.append(r)
 assert e==0
 return out
def sta(e,last):
 a1=un(e)+[last]
 az=[0]*10
 for j,i in enumerate(ix):az[i]=2*(a1[j]+1)
 az[ax]=85-sum(az)
 out=F(1)
 for i,j,t,w in RED:
  x,y=az[i],az[j]
  assert x>0 and y>0
  if t:
   out*=beta(x,y);az.append(x+y)
  else:
   out*=beta(17-x,17-y);az.append(x+y-17)
 aa=[az[e[1]] for e in RS]
 assert all(a%2==0 and 0<a<17 for a in aa)
 aa=[a//2 for a in aa]
 key=min((tuple(aa[i] if i is not None else 0 for i in Q),tuple(sorted(tuple(aa[j] for j in r) for r in R))) for Q,R in can)
 return key,out
value=Counter();total=0
for last in range(8):
 P=np.zeros(8**8,dtype=np.int64)
 for k,bl,hl,bd in blocks:
  for r in range(last+1):
   hi,hc=hl[last-r]
   for ri,rc in bl[r]:
    np.add.at(P,hi+ri,hc*(k*rc))
 nz=np.flatnonzero(P)
 for e,n in zip(nz,P[nz]):
  k,w=sta(int(e),last)
  value[k]+=int(n)*w
 total+=len(nz)
 print('face',f,'packed slice',last,len(nz),'accumulated orbit count',len(value),flush=True)
acc=[F(0),F(0)]
true=0
for (d0,s0),v0 in value.items():
 if not v0:continue
 true+=1
 B0=otp.three_terminal(s0,d0,F(17,2))
 for i in range(2):acc[i]+=B0[i]*v0
out=[v/480 for v in acc]
print('canonical quotient rho before outward face sign, incl π/2:',out,'pi^3,pi^5','monomials',total,'orbits',true,flush=True)
assert out==([F(14119579,4082400),-F(2453551,7257600)] if f==6 else [-F(1243,583200),F(407,1036800)])

