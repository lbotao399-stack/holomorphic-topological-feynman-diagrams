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
from math import comb, lcm
from itertools import product
@lru_cache(None)
def radial_moment(A,B):
 # exponents of |z| and z respectively
 p=tuple(i+j for i,j in zip(A,B));m=len(p);N=sum(p)+m-2
 C=F(prod(factorial(i) for i in p),2**(N+1))
 t=0
 for mask in range(1,(1<<m)-1):
  pplus=sum(p[i]+1 for i in range(m) if mask>>i&1)-1
  parity=sum(B[i] for i in range(m) if not mask>>i&1)&1
  t+=(-1)**parity*comb(N,pplus)
 return C*t

def p_stencil(k):
 return tuple(F(comb(k,l)*2**l*factorial(2*k-l),factorial(k)) for l in range(k+1))

def q_stencil(k):
 # h^2 deformed rim polynomial, Pochhammer factor removed
 if k==0:return (F(0),)
 return tuple(F(k*2**l*factorial(2*k+2-l)*((comb(k,l) if l<=k else 0)+comb(k+2,l)),24*factorial(k)) for l in range(k+3))

def integ(poly,B):
 return sum(prod(p[i] for p,i in zip(poly,A))*radial_moment(A,B) for A in product(*(range(len(p)) for p in poly)))

@lru_cache(None)
def radial_second_template(K):
 Ps=tuple(map(p_stencil,K));Qs=tuple(map(q_stencil,K)); M=len(K)
 z=(0,)*M
 L=integ(Ps,z)
 assert L==F(comb(2*(sum(K)+M-1),sum(K)+M-1),2**(M-1))*prod(map(factorial,K))
 L2=sum(integ(Ps[:i]+(Qs[i],)+Ps[i+1:],z) for i in range(M) if K[i])
 G=[[(integ(Ps,tuple(int(k==i)+int(k==j) for k in range(M)))) for j in range(M-1)] for i in range(M-1)]
 return L,L2,G

def mode_normalized_first_two(a,b,q):
 # Cut passed as a[0]; b[0] joins anchor to first unanchored vertex.
 q=F(q);lam=q-1;K=tuple(x-1 for x in b); M=len(K)
 L,L2,G=radial_second_template(K)
 gamma=[2*a[i]-2*q+b[i-1]+b[i] for i in range(1,M)]
 delta=[sum(gamma[i:]) for i in range(M-1)]
 L2+=F(1,2)*sum(G[i][j]*d*e for i,d in enumerate(delta) for j,e in enumerate(delta))
 L2-=L*sum((lam-j)**2 for j in range(1,int(lam)+1))
 C=lam**(M-1)/factorial(int(2*lam)-1)*prod(prod(lam-k+i for i in range(k)) for k in K)
 return C*L,C*L2


K=7;lam=F(15,2);M=5
ang_corr=sum((lam-j)**2 for j in range(1,int(lam)+1))
all_c=F(0);all_c2=F(0)
@lru_cache(None)
def form(r):
 L,E,G=radial_second_template(r)
 E-=ang_corr*L
 C=prod(map(factorial,r))
 E/=C;G=[[w/C for w in v] for v in G];L/=C
 D=lcm(L.denominator,E.denominator,*(w.denominator for v in G for w in v))*2
 return D,int(E*D),np.array([[int(w*D/2) for w in row] for row in G],dtype=object),L
def add_v(acc,c,e):
 # e are original packed exponents (one less than Schwinger powers).
 t=e[:,[6,7,8,4,5]]; kk=t.sum(axis=1)
 if kk[0]==7:
  assert np.all(kk==7)
  acc[1]+=sum(c)
  return
 rid=t@np.array([8**j for j in range(5)],dtype=np.int64)
 for rr in np.unique(rid):
  select=rid==rr;w=c[select];es=e[select]
  rim=tuple((int(rr)>>(3*j))&7 for j in range(5))
  D,E,G,L=form(rim)
  b1=np.asarray(rim,dtype=np.int16)+1
  a=es[:,[2,3,0,1]]+1
  delta=np.cumsum((2*a-17+b1[:4]+b1[1:])[:,::-1],axis=1)[:,::-1]
  z=delta.astype(object)
  tr=E+np.sum((z@G)*z,axis=1)
  acc[0]+=F(sum(w*tr),D)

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
 val=0;tally=0;acc0=[F(0),0]
 for last,(rr,ww) in enumerate(R):
  if last>K or not len(rr):continue
  digits=np.column_stack([((rr>>(3*j))&7).astype(np.int16) for j in range(8)]+[np.full(len(rr),last,dtype=np.int16)])
  hsum=digits[:,4:].sum(axis=1)
  for su in np.unique(cs):
   for kk in (6,7):
    mask=hsum==kk-su;dgs=digits[mask];ws=ww[mask]
    if not len(dgs):continue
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
     if len(a0):
      add_v(acc0,v,e)
      if kk==6: val+=sum(v)
      tally+=len(a0)
 sum_u+=val;min_n+=tally;all_c+=acc0[0];all_c2+=acc0[1]
 print("exact minimum-rim asymptotic block",blocks,tuple(A),N0,tally,val,"RSS",rss(),flush=True)
 del R
 if opt.first is not None and blocks>=opt.first:break
common=F(1,2**6)*F(prod(range(1,14,2))**5,480*prod(range(1,16,2))**5)
from math import comb
angular=lam**(M-1)/factorial(int(2*lam)-1)
radial=F(comb(2*(6+M-1),6+M-1),2**(M-1))
next_radial=F(comb(2*(7+M-1),7+M-1),2**(M-1))
analytic=angular*radial*common*sum_u
if opt.first is None:
 assert blocks==30 and min_n>0
 assert analytic==F(4199,2688)
 second=angular*common*(all_c+next_radial*all_c2/2)
 assert second==F(7934495,7168)
 assert sum_u==86951854080000 and all_c==35400655093579776000 and all_c2==30668452429824000
 assert min_n==15614974
 print("W5_EXACT_NEXT_NORM_XMINUS8",second,"min-level correction",all_c,"next-level integer",all_c2,flush=True)
 print("W5_EXACT_LEADING_NORM_XMINUS6",str(analytic),"weighted integer",sum_u,"pairs",min_n,"blocks",blocks,flush=True)
else:
 print("partial block check only",str(analytic),flush=True)
