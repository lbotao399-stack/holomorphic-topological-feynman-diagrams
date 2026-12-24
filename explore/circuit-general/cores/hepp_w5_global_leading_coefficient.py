from collections import Counter
from itertools import combinations
from math import factorial,prod
from fractions import Fraction as F
from functools import lru_cache
import sys
import sympy as S
import numpy as np
E0=[(0,1),(0,2),(0,3),(0,4),(0,5),(1,2),(2,3),(3,4),(4,5),(5,6),(6,1)]
f=9
r,s=E0[f]
E=[tuple(r if v==s else v for v in edge) for i,edge in enumerate(E0) if i!=f]
assert E==[(0,1),(0,2),(0,3),(0,4),(0,5),(1,2),(2,3),(3,4),(4,5),(5,1)]
ax=2;N=10;allx=tuple(range(N));ix=tuple(e for e in allx if e!=ax)
VV=sorted({v for edge in E for v in edge})
B=S.Matrix([[int(v==a)-int(v==b) for a,b in E] for v in VV[1:]])
# three columns encode source at p=0 with e6 merged at 5, or 1, and one common p slope
src=S.Matrix([[2,3,0],[0,0,0],[1,1,1],[-2,-2,0],[1,0,0]])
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
YY=[[{} for e in allx] for k in range(2)];U={}
for t in combinations(allx,5):
 T=B[:,t]
 if not d(T):continue
 mask=sum(WB[i] for i in allx if i not in t)
 U[mask]=1
 for i,v in zip(t,(T.inv()*src).tolist()):
  for j in range(2):
   if v[j]:YY[j][i][mask]=int(v[j])
   if v[2]:YY[j][i][mask+HM]=int(v[2])
def acc(A,B,s=1):
 for k,w in B.items():A[k]=A.get(k,0)+s*w
def mul(A,B):
 out={}
 for i,x in A.items():
  for j,y in B.items():
   k=i+j;out[k]=out.get(k,0)+x*y
 return {k:v for k,v in out.items() if v}

from math import lcm
def rimdegree(e):
 return sum((e>>(BD*j))&31 for j in range(4,9))
def sparse_average_hol(YY,H,kmax):
 A={}
 for side,Y in enumerate(YY):
  term=[]
  for i in H:
   v=Y[i];low=min(map(rimdegree,v),default=99)
   term.append((low,v))
  lb=sum(q for q,_ in term)
  if lb>kmax:continue
  term=[[(u,rimdegree(u),c) for u,c in v.items() if rimdegree(u)<=low+kmax-lb] for low,v in term]
  term.sort(key=len)
  bound=sum(min(t[1] for t in v) for v in term)
  P={(0,0):1}
  for Z in term:
   bound-=min(t[1] for t in Z)
   Q={}
   for (u,a),w in P.items():
    for v,b,c in Z:
     if a+b+bound>kmax:continue
     uv=(u+v,a+b)
     Q[uv]=Q.get(uv,0)+w*c
   P={k:v for k,v in Q.items() if v}
  for (u,deg),c in P.items():
   p,v=divmod(u,HM)
   assert p<6
   A[v]=A.get(v,0)+(-1)**side*c*(60//(p+1))
 A={v:c for v,c in A.items() if c}
 R=[[] for _ in range(8)]
 for e,c in A.items():
  h=(e>>(8*BD))&31
  w=sum(((e>>(BD*j))&31)<<(3*j) for j in range(8))
  R[h].append((w,c))
 return [(np.array([e for e,c in r],dtype=np.int64),np.array([c for e,c in r],dtype=np.int64)) for r in R],len(A)
def rss():
 with open('/proc/self/status') as f:
  return next(v.split(':',1)[1].strip() for v in f if v.startswith('VmRSS:'))

# Exact asymptotic, no radial transfer, streamed per Wick block.
from argparse import ArgumentParser
arg=ArgumentParser();arg.add_argument("--first",type=int);opt=arg.parse_args()
K=6;lam=F(15,2);M=5
Hsp=np.array([prod(range(1,2*(8-i),2)) for i in range(9)],dtype=object)
Hax=np.array([factorial((17-i)//2-1) if i%2 and i<17 else 0 for i in range(18)],dtype=object)
Hri=np.array([factorial(i) for i in range(9)],dtype=object)
counts=Counter();min_n=0;blocks=0;sum_u=0
for A in combinations(ix,4):
 H=tuple(i for i in ix if i not in A)
 k=cd((ax,*A))*cd(H)*(-1)**sum(i>j for i in A for j in H)
 if not k:continue
 a,b,c,d0=A
 P=mul(num(a,b),num(c,d0))
 acc(P,mul(num(a,c),num(b,d0)))
 acc(P,mul(num(a,d0),num(b,c)))
 P={e:v for e,v in P.items() if v}
 if not P:continue
 blocks+=1
 pmin=min(map(rimdegree,P))
 R,N0=sparse_average_hol(YY,H,K-pmin)
 if not N0:continue
 cov=np.array([tuple((e>>(BD*j))&31 for j in range(9)) for e in P],dtype=np.int16)
 W=np.array(list(P.values()),dtype=np.int64)
 cs=cov[:,4:].sum(axis=1)
 amax=cov.max(axis=0)
 assert int(amax.max())+5<10
 val=0;tally=0
 for last,(rr,ww) in enumerate(R):
  if last>K or not len(rr):continue
  digits=np.column_stack([((rr>>(3*j))&7).astype(np.int16) for j in range(8)]+[np.full(len(rr),last,dtype=np.int16)])
  hsum=digits[:,4:].sum(axis=1)
  for su in np.unique(cs):
   mask=hsum==K-su;dgs=digits[mask];ws=ww[mask]
   for u,q in zip(cov[cs==su],W[cs==su]):
    e=dgs+u
    axv=85-2*(e.sum(axis=1)+9)
    ok=(axv>0)&(axv<17)
    a0=axv[ok];e=e[ok]
    v=(ws[ok].astype(object)*int(q))*int(k)
    sh=e.sum(axis=1)-23
    assert np.all(sh>=0)
    v*=16*Hax[a0]*np.left_shift(1,sh).astype(object)
    for i in range(4):v*=Hsp[e[:,i]+1]
    for i in range(4,9):v*=Hri[e[:,i]]
    val+=sum(v)
    tally+=len(a0)
 sum_u+=val;min_n+=tally
 print("exact minimum-rim asymptotic block",blocks,tuple(A),N0,tally,val,"RSS",rss(),flush=True)
 del R
 if opt.first is not None and blocks>=opt.first:break
common=F(1,2**K)*F(prod(range(1,14,2))**5,480*prod(range(1,16,2))**5)
from math import comb
angular=lam**(M-1)/factorial(int(2*lam)-1)
radial=F(comb(2*(K+M-1),K+M-1),2**(M-1))
analytic=angular*radial*common*sum_u
if opt.first is None:
 assert blocks==30 and min_n>0
 print("W5_EXACT_LEADING_NORM_XMINUS6",str(analytic),"weighted integer",sum_u,"pairs",min_n,"blocks",blocks,flush=True)
else:
 print("partial block check only",str(analytic),flush=True)
