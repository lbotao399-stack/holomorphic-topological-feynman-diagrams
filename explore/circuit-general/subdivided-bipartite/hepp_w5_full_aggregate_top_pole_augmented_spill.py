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

def hol9(Y,H,node):
 terms=[]
 for i in H:
  v={}
  for u,c in Y[i].items():
   j,e=divmod(u,HM)
   v[e]=v.get(e,0)+c*(4 if j==0 else node)
  v={e:c for e,c in v.items() if c}
  if not v:return None
  E=np.array([tuple((e>>(BD*j))&31 for j in range(9)) for e in v],dtype=np.int64)
  terms.append((E,list(v.values())))
 terms.sort(key=lambda t:len(t[1]))
 bound=prod(sum(map(abs,c)) for e,c in terms)
 assert bound*180*60<2**63
 nz=np.array([0],dtype=np.int64);cs=np.array([1],dtype=np.int64);B=1
 for j,(e,c) in enumerate(terms,1):
  radial=j+1
  if B==1:idx=nz.copy()
  else:idx=sum(((nz//B**k)%B)*radial**k for k in range(9))
  E=e@np.array([radial**k for k in range(9)],dtype=np.int64)
  P=np.zeros(radial**9,dtype=np.int64)
  for ep,w in zip(E,c):np.add.at(P,idx+ep,cs*w)
  if j==5:return P
  nz=np.flatnonzero(P);cs=P[nz];B=radial
 assert False
def average_hol(YY,H):
 # Boole's five uniform nodes integrate each degree <=5 source polynomial.
 A=np.zeros(6**9,dtype=np.int64)
 for j,w in enumerate((7,32,12,32,7)):
  for side,Y in enumerate(YY):
   Q=hol9(Y,H,j)
   if Q is not None:
    # Reuse the temporary 9-dimensional tensor; no second product tensor.
    Q*=w*(-1)**side
    A+=Q
    del Q
 nz=np.flatnonzero(A)
 vals=A[nz]
 # At p=j/4 each weight is scaled by 4^5 and Boole denominator 90;
 # renormalize to old denominator 60 with exact divisibility.
 top=vals*60;den=90*4**5
 assert np.all(top%den==0)
 vals=top//den
 tt=tuple((nz//6**j)%6 for j in range(9))
 mx=[int(t.max()) if len(t) else 0 for t in tt]
 E=sum(tt[j]*8**j for j in range(8))
 return [(E[tt[8]==j],vals[tt[8]==j]) for j in range(8)],len(nz),mx,int(np.sum(np.abs(vals)))
def rss():
 with open('/proc/self/status') as f:
  return next(v.split(':',1)[1].strip() for v in f if v.startswith('VmRSS:'))
from pathlib import Path
from tempfile import TemporaryDirectory
import os, shutil
SPILL_CAP=int(os.environ.get("W5_SPILL_LIMIT_BYTES","1073741824"))
assert 0<SPILL_CAP<=2147483648
spill_dir=TemporaryDirectory(prefix="ht-w5-exact-",dir=os.environ.get("W5_SPILL_DIR","/tmp"))
spill=Path(spill_dir.name)
assert shutil.disk_usage(spill).free>SPILL_CAP
bytes_used=0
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
 R,N0,mx,L1=average_hol(YY,H)
 if not N0:continue
 for j in range(9):
  assert max(e>>(BD*j)&31 for e in P)+mx[j]<8
 bd=abs(k)*sum(map(abs,P.values()))*L1
 filebase=len(blocks)
 for j,(xs,cs) in enumerate(R):
  assert not xs.size or (0<=xs.min()<=xs.max()<8**8)
  out=spill/f"h-{filebase}-{j}.npy"
  block=np.empty((2,len(xs)),dtype=np.int64)
  block[0]=xs;block[1]=cs
  assert bytes_used+block.nbytes+256<=SPILL_CAP
  with out.open("xb") as out_file:np.save(out_file,block,allow_pickle=False)
  size=out.stat().st_size
  assert block.nbytes<=size<=block.nbytes+256
  bytes_used+=size
  del block
 blocks.append((int(k),chunks(P),filebase,bd))
 del R
 print('generating face block',f,A,len(P),N0,'RSS',rss(),flush=True)
assert sum(t[-1] for t in blocks)<2**63

CAP=3000000
states=np.empty((CAP,10),dtype=np.uint8);coef=np.empty(CAP,dtype=np.int64)
counts=Counter();count=0;nstate=0
def reflect(e):
 v=tuple((e>>(3*j))&7 for j in range(8))
 return sum(t<<(3*j) for j,t in enumerate((*v[:4][::-1],*v[4:][::-1])))
for last in range(8):
 P=np.zeros(8**8,dtype=np.int64)
 for k,bl,base,bd in blocks:
  for r in range(last+1):
   if not bl[r]:continue
   hi,hc=np.load(spill/f'h-{base}-{last-r}.npy',allow_pickle=False)
   for ri,rc in bl[r]:
    np.add.at(P,hi+ri,hc*(k*rc))
 nz=np.flatnonzero(P)
 ids=np.unique(np.minimum(nz,reflect(nz)))
 rr=reflect(ids)
 vv=P[ids]+P[rr]*(rr!=ids)
 good=vv!=0;ee=ids[good];vv=vv[good];num0=len(vv)
 assert nstate+num0<=CAP
 ex=tuple(((ee>>(3*j))&7).astype(np.int16)+1 for j in range(8))+(np.full(num0,last+1,dtype=np.int16),)
 # ix=(0,1,3,4,5,6,7,8,9), so the cut-spoke order is 3,4,0,1 and
 # the rim order rotated after anchor 3 is 7,8,9,5,6.
 ax2=85-2*sum(ex)
 assert np.all(ax2>0) and np.all(ax2<17) and np.all(ax2%2==1)
 cut=(ax2,ex[2],ex[3],ex[0],ex[1],ex[6],ex[7],ex[8],ex[4],ex[5])
 states[nstate:nstate+num0]=np.stack(cut,axis=1).astype(np.uint8)
 coef[nstate:nstate+num0]=vv
 rk=sum(cut[5:])
 uk,uc=np.unique(rk,return_counts=True)
 counts.update({int(k):int(v) for k,v in zip(uk,uc)})
 nstate+=num0;count+=len(nz)
 print('global W5 difference slice',last,len(nz),'current orbit count',nstate,'RSS',rss(),flush=True)
 del P
assert count==4655779 and nstate==2614811
print('global physically weighted W5 finite difference monomials',count,'reflected states',nstate,'rim sums',sorted(counts.items()),flush=True)
states=states[:nstate];coef=coef[:nstate]
del hi,hc,blocks
print('global W5 deleted spilled coefficient files',bytes_used,'RSS',rss(),flush=True)
spill_dir.cleanup()
import gc
gc.collect()
"""One-contour grouped exact-integer mode evaluator for the physical q=17/2 W5."""
from fractions import Fraction as F
from functools import lru_cache
from math import factorial, lcm, prod
import numpy as np

@lru_cache(None)
def tables(n):
 # For a left integer intercept t, c=t-delta. Strict convergence at mode
 # zero gives |c| <= 14-k whenever any left ladder is present.
 M=np.empty((8,29,3),dtype=object);M.fill(F(0))
 N=1
 for k in range(8):
  for c in range(-14+k,15-k):
   den=[c-k+2*j for j in range(k+1) if c-k+2*j]
   right=[c+k-2*j-2*n-15 for j in range(k+1)]
   assert max(right)<0
   den+=right
   D0=F(1,prod(den))
   H1=sum(F(1,d) for d in den);H2=sum(F(1,d*d) for d in den)
   C=(D0,-H1*D0,(H1*H1+H2)*D0/2)
   for i,v in enumerate(C):
    M[k,c+14,i]=v;N=lcm(N,v.denominator)
 O=np.empty(M.shape,dtype=object)
 for ji in np.ndindex(M.shape):O[ji]=int(M[ji]*N)
 return O,N

def integer_transport(st,c):
 da=st[:,0].astype(np.int64);a=st[:,1:5].astype(np.int64)
 k=st[:,5:10].astype(np.int64)-1
 AX=np.array([factorial((17-i)//2-1) if i%2 and i<17 else 0 for i in range(18)],dtype=object)
 SP=np.array([prod(range(1,2*(8-i),2)) for i in range(9)],dtype=object)
 RI=np.array([factorial(i) for i in range(8)],dtype=object)
 K=np.sum(k,axis=1)
 shift=np.sum(a,axis=1)+2*K+5-32+5
 assert np.all(shift>=0) and np.all(shift<63)
 W=c.astype(object)*16*AX[da]*np.left_shift(1,shift).astype(object)*(1-2*((K+5)%2)).astype(object)
 for i in range(4):W*=SP[a[:,i]]
 for j in range(5):W*=RI[k[:,j]]
 ga=2*a-15+k[:,:4]+k[:,1:]
 d=np.column_stack([np.cumsum(ga[:,::-1],axis=1)[:,::-1],np.zeros(len(st),dtype=np.int64)])
 return k,d,W

def evaluate(st,c,n,chunk=12000):
 assert len(st)==len(c)>0 and st.shape[1]==10
 B,L=tables(n)
 tot=0
 for lo in range(0,len(st),chunk):
  x=st[lo:lo+chunk];w=c[lo:lo+chunk]
  kk,dd,W=integer_transport(x,w)
  for t in range(-14,15):
   u=t-dd
   p=np.sum((np.abs(u)<=kk)&(((u+kk)%2)==0),axis=1)
   for j in (1,2,3):
    sel=p==j
    if not np.any(sel):continue
    K=kk[sel];D=u[sel]
    assert np.all(np.abs(D)<=14-K)
    P=B[K,D+14,:j];ww=W[sel]
    A0=P[:,0,0];A1=P[:,0,1] if j>1 else None;A2=P[:,0,2] if j>2 else None
    for e in range(1,5):
     if j>2:A2=A2*P[:,e,0]+A1*P[:,e,1]+A0*P[:,e,2]
     if j>1:A1=A1*P[:,e,0]+A0*P[:,e,1]
     A0=A0*P[:,e,0]
    R=(A0,A1,A2)[j-1]
    tot+=sum(ww*R)
 lam=F(15,2);x=n+lam
 S0=480*prod(range(1,16,2))**5
 factor=F(prod(range(1,14,2))**5,S0*L**5)
 angular=lam**4*x*F(prod(n+j for j in range(1,15)),factorial(14))
 return tot*factor*angular

"""Extract all fifteen top principal coefficients from packed W5 states.

This is an independent path to polynomial data: no finite n modes are used.
Inputs are recorded packed states, signed coefficients. The return maps
x0 -> (order in x, exact top Laurent coefficient, contributing states/positions).
"""
from fractions import Fraction as F
from functools import lru_cache
from math import comb,factorial,lcm,prod
import numpy as np


@lru_cache(None)
def pole_table(z):
 M=np.empty((8,29),dtype=object);M.fill(F(0));L=1
 for k in range(8):
  for c in range(-14+k,15-k):
   ds=[c-k+2*j for j in range(k+1) if c-k+2*j]
   ds += [c+k-2*j-z for j in range(k+1) if c+k-2*j-z]
   w=F(1,prod(ds));M[k,c+14]=w;L=lcm(L,w.denominator)
 for i in np.ndindex(M.shape):M[i]=int(M[i]*L)
 return M,L

def top_principal(st,coef,chunk=12000,positions=tuple(range(15))):
 assert len(st)==len(coef)>0 and st.shape[1]==10
 tot={z:0 for z in positions};counts={z:0 for z in positions}
 # Produce small shared, integer-scaled regular denominator tables.
 B={z:pole_table(z) for z in positions}
 residue={(p,r):F((-1)**(p-1)*comb(p+r-2,p-1),(-2)**(p+r-1)) for p,r in ((2,3),(3,2),(3,3))}
 Rden=lcm(*(v.denominator for v in residue.values()))
 for lo in range(0,len(st),chunk):
  K,Delta,W=integer_transport(st[lo:lo+chunk],coef[lo:lo+chunk])
  for t in range(-14,15):
   C=t-Delta
   Lp=np.sum((np.abs(C)<=K)&(((C+K)%2)==0),axis=1)
   # Top integer and half-integer orders require at least 2 left ladders.
   keep=Lp>=2
   if not np.any(keep):continue
   CC=C[keep];KK=K[keep];ww=W[keep];pp=Lp[keep]
   for z in positions:
    UU=CC-z
    rr=np.sum((np.abs(UU)<=KK)&(((UU+KK)%2)==0),axis=1)
    valid=(pp+rr==(5 if z%2 else 6))
    if not np.any(valid):continue
    rrm=rr[valid];ppm=pp[valid]
    K0=KK[valid];C0=CC[valid]
    assert np.all(np.abs(C0)<=14-K0)
    G,Sc=B[z]
    factors=np.prod(G[K0,C0+14],axis=1)
    fac=np.array([int(Rden*residue[int(p),int(r)]) for p,r in zip(ppm,rrm)],dtype=object)
    tot[z]+=sum(ww[valid]*factors*fac)
    counts[z]+=int(np.count_nonzero(valid))
  if (lo//chunk)%25==0:print("grouped top-contour residue progress",min(lo+chunk,len(st)),len(st),flush=True)
 out={};s0=480*prod(range(1,16,2))**5
 lam=F(15,2)
 for z in positions:
  x0=F(z,2);zero=(z==0 or z%2==1)
  ang=lam**4*prod(x0+j-lam for j in range(1,15) if x0+j-lam)/factorial(14)
  if z:ang*=x0
  const=F(prod(range(1,14,2))**5,Rden*s0*B[z][1]**5)
  order=(4 if z==0 else 3 if z%2 else 5)
  out[z]=(order,ang*const*tot[z],counts[z])
 return out

def numerator_nodes(poles):
 D0=480*prod(range(1,16,2))**5*2**14*factorial(14)
 powers={0:2}|{z*z:3 if z%2 else 5 for z in range(1,15)}
 out={}
 for z,(order,r,cnt) in poles.items():
  Y=z*z;M=powers[Y]
  scale=(16 if z==0 else (4*z)**M)
  Drest=prod((Y-R)**k for R,k in powers.items() if R!=Y)
  v=D0*Drest*r*scale
  assert v.denominator==1,(z,v)
  out[Y]=int(v)
 return out


def endpoint_next(st,coef,chunk=12000):
 """Exact x=7 order four, independent of the top principal parts and modes."""
 z=14
 M=np.empty((8,29,3),dtype=object);M.fill(F(0));Sc=1
 for k in range(8):
  for c in range(-14+k,15-k):
   U=[c-k+2*j for j in range(k+1) if c-k+2*j]
   V=[c+k-2*j-z for j in range(k+1) if c+k-2*j-z]
   q=F(1,prod(U+V))
   hr=sum(F(1,t) for t in V);ha=sum(F(1,t) for t in U+V)
   m=(q,q*hr,q*ha)
   for j,w in enumerate(m):M[k,c+14,j]=w;Sc=lcm(Sc,w.denominator)
 for i in np.ndindex(M.shape):M[i]=int(M[i]*Sc)
 lam=F(15,2);x=F(7)
 loga=1/x+sum(1/(x+j-lam) for j in range(1,15))
 def coeff(p,r):
  ell=p+r-1
  f=F((-1)**(p-1)*comb(p+r-2,p-1),(-2)**ell)
  if ell==4:return f,F(0),F(0)
  g=F((-1)**(p-2)*comb(p+r-3,p-2),(-2)**(ell-1))
  return f*loga,2*f,-g
 mc={(p,r):coeff(p,r) for p,r in ((2,3),(3,2),(3,3))}
 S=lcm(*(w.denominator for v in mc.values() for w in v))
 MM={i:tuple(int(w*S) for w in v) for i,v in mc.items()}
 tot=0;cnt=0
 for lo in range(0,len(st),chunk):
  K,Delta,W=integer_transport(st[lo:lo+chunk],coef[lo:lo+chunk])
  for t in range(-14,15):
   C=t-Delta;R=C-z
   p=np.sum((np.abs(C)<=K)&(((C+K)%2)==0),axis=1)
   r=np.sum((np.abs(R)<=K)&(((R+K)%2)==0),axis=1)
   for pr,m in MM.items():
    keep=(p==pr[0])&(r==pr[1])
    if not np.any(keep):continue
    kk=K[keep];cc=C[keep];w=W[keep]
    assert np.all(np.abs(cc)<=14-kk)
    B=M[kk,cc+14]
    B0=B[:,0,0];B1=B[:,0,1];B2=B[:,0,2]
    for j in range(1,5):
     B1=B1*B[:,j,0]+B0*B[:,j,1]
     B2=B2*B[:,j,0]+B0*B[:,j,2]
     B0=B0*B[:,j,0]
    tot+=sum(w*(m[0]*B0+m[1]*B1+m[2]*B2))
    cnt+=len(B0)
 s0=480*prod(range(1,16,2))**5
 A=lam**4*x*prod(x+j-lam for j in range(1,15))/factorial(14)
 return tot*A*F(prod(range(1,14,2))**5,S*s0*Sc**5),cnt

def endpoint_numerator_derivative(top,next0):
 D0=480*prod(range(1,16,2))**5*2**14*factorial(14)
 powers={0:2}|{z*z:3 if z%2 else 5 for z in range(1,15)}
 y=196;x=F(7);m=powers[y]
 Drest=prod((y-r)**k for r,k in powers.items() if r!=y)
 Dlog=sum(F(k,y-r) for r,k in powers.items() if r!=y)
 out=D0*Drest*((8*x)**(m-1)*(next0+F(m,2*x)*top)+Dlog*(8*x)**m*top)
 assert out.denominator==1
 return int(out)

import json
R=top_principal(states,coef)
assert len(R)==15
for z,(p,v,c) in sorted(R.items()):print("PHYSICAL_W5_TOP_LAURENT_COEFFICIENT",z,p,str(v),c,flush=True)
T=numerator_nodes(R)
assert len(T)==15
print("PHYSICAL_W5_EXACT_NUMERATOR_POLE_NODES_JSON",json.dumps({str(i):str(v) for i,v in sorted(T.items())}),flush=True)

next0,N0=endpoint_next(states,coef)
Q=endpoint_numerator_derivative(R[14][1],next0)
print("PHYSICAL_W5_EXACT_ENDPOINT_NEXT_LAURENT",str(next0),N0,flush=True)
print("PHYSICAL_W5_EXACT_NUMERATOR_ENDPOINT_DERIVATIVE",str(Q),flush=True)
