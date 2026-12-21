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
# Four antisymmetric source values, each at ear midpoint and doubled.
COLS=tuple((t,side) for t in (2,-2,1,-1) for side in (0,1))
WGT=(1,-1,-1,1,-2,2,2,-2)
src=S.Matrix([[2+2*t+2*side,-2+2*t,3,-2-2*t,4-2*t-2*side] for t,side in COLS]).T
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
YY=[[{} for e in allx] for k in COLS];U={}
for t in combinations(allx,5):
 T=B[:,t]
 if not d(T):continue
 mask=sum(WB[i] for i in allx if i not in t)
 U[mask]=1
 for i,v in zip(t,(T.inv()*src).tolist()):
  for j,x in enumerate(v):
   if x:YY[j][i][mask]=int(x)
def acc(A,B,s=1):
 for k,w in B.items():A[k]=A.get(k,0)+s*w
def mul(A,B):
 out={}
 for i,x in A.items():
  for j,y in B.items():
   k=i+j;out[k]=out.get(k,0)+x*y
 return {k:v for k,v in out.items() if v}

def hol9(Y,H):
 terms=[]
 for i in H:
  v=Y[i]
  if not v:return None
  E=np.array([tuple((e>>(BD*j))&31 for j in range(9)) for e in v],dtype=np.int64)
  terms.append((E,list(v.values())))
 terms.sort(key=lambda t:len(t[1]))
 bound=prod(sum(map(abs,c)) for e,c in terms)
 assert bound*5*12<2**63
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
 # This signed symmetric finite difference extracts exactly t^3, since
 # the all-A t^5 terms of the two cores coincide before packing.
 A=np.zeros(6**9,dtype=np.int64)
 for Y,w in zip(YY,WGT):
  Q=hol9(Y,H)
  if Q is not None:
   Q*=w
   A+=Q
   del Q
 nz=np.flatnonzero(A)
 vals=A[nz]
 # 12 from the cubic stencil, 2^5 from doubled midpoint sources;
 # 60 is the old source integration scale.
 top=vals*5;den=32
 assert np.all(top%den==0)
 vals=top//den
 tt=tuple((nz//6**j)%6 for j in range(9))
 mx=[int(t.max()) if len(t) else 0 for t in tt]
 E=sum(tt[j]*8**j for j in range(8))
 return [(E[tt[8]==j],vals[tt[8]==j]) for j in range(8)],len(nz),mx,int(np.sum(np.abs(vals)))
from math import comb,lcm
from itertools import product
import numpy as np
def build_cubic():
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

 CAP=6000000
 state_shards=[];coef_shards=[]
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
  state_shards.append(np.stack(cut,axis=1).astype(np.uint8));coef_shards.append(vv)
  rk=sum(cut[5:])
  uk,uc=np.unique(rk,return_counts=True)
  counts.update({int(k):int(v) for k,v in zip(uk,uc)})
  nstate+=num0;count+=len(nz)
  print('global W5 difference slice',last,len(nz),'current orbit count',nstate,'RSS',rss(),flush=True)
  del P
 assert 0<nstate<=CAP and nstate<=count
 print('global physically weighted W5 finite difference monomials',count,'reflected states',nstate,'rim sums',sorted(counts.items()),flush=True)
 states=np.concatenate(state_shards);coef=np.concatenate(coef_shards)
 del state_shards,coef_shards
 del hi,hc,blocks
 print('global W5 deleted spilled coefficient files',bytes_used,'RSS',rss(),flush=True)
 spill_dir.cleanup()
 import gc
 gc.collect()
 return states,coef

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


lam=F(15,2);M=5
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


def asymptotic_from_states(states,coef):
 kk0=states[:,5:10].sum(axis=1).astype(np.int16)-5
 K0=int(kk0.min());assert K0>=4
 AX=np.array([factorial((17-i)//2-1) if i%2 and i<17 else 0 for i in range(18)],dtype=object)
 SP=np.array([prod(range(1,2*(8-i),2)) for i in range(9)],dtype=object)
 RI=np.array([factorial(i) for i in range(8)],dtype=object)
 Aint=0;Bint=0;Q0=F(0)
 for K in (K0,K0+1):
  ids=np.flatnonzero(kk0==K); S=states[ids];co=coef[ids]
  if not len(ids):continue
  rims=S[:,5:10].astype(np.int64)-1
  a=S[:,1:5].astype(np.int64)
  U=co.astype(object)*16*AX[S[:,0]]*np.left_shift(1,a.sum(axis=1)+K+5-32).astype(object)
  for i in range(4):U*=SP[a[:,i]]
  for i in range(5):U*=RI[rims[:,i]]
  if K==K0+1:Bint=sum(U);continue
  Aint=sum(U)
  rid=rims@np.array([8**j for j in range(5)],dtype=np.int64)
  for r in np.unique(rid):
   pick=rid==r;k=tuple((int(r)>>(3*j))&7 for j in range(5))
   D,E,G,_=form(k)
   aa=a[pick];b=np.array(k,dtype=np.int64)+1
   delta=np.cumsum((2*aa-17+b[:4]+b[1:])[:,::-1],axis=1)[:,::-1].astype(object)
   z=E+np.sum((delta@G)*delta,axis=1)
   Q0+=F(sum(U[pick]*z),D)
 angular=F(15,2)**4/factorial(14)
 normal=F(prod(range(1,14,2))**5,480*prod(range(1,16,2))**5*2**K0)
 r0=F(comb(2*(K0+4),K0+4),16)
 r1=F(comb(2*(K0+5),K0+5),16)
 A=angular*normal*r0*Aint
 B=angular*normal*(Q0+r1*Bint/2)
 return K0,A,B,(Aint,Q0,Bint)

def states_data():
 if args.resume_state:
  import hashlib
  with open(args.resume_state,"rb") as h:sha=hashlib.file_digest(h,"sha256").hexdigest()
  if args.expect_sha256:assert args.expect_sha256==sha
  with np.load(args.resume_state,allow_pickle=False) as a:
   assert str(a['source_tag'])=='cubic-S-plus-tA-source-20261221'
   st=a['states'];co=a['coef']
  assert st.dtype==np.uint8 and co.dtype==np.int64 and len(st)==len(co)
  print("loaded cubic packed state archive",len(st),sha,flush=True);return st,co
 st,co=build_cubic()
 if args.state_output:
  import hashlib
  with open(args.state_output,"xb") as h:
   np.savez(h,states=st,coef=co,source_tag="cubic-S-plus-tA-source-20261221")
  with open(args.state_output,"rb") as h:sha=hashlib.file_digest(h,"sha256").hexdigest()
  print("wrote cubic packed state archive",len(st),sha,flush=True)
 return st,co
if __name__=="__main__":
 import argparse,json,multiprocessing as mp
 from time import monotonic
 parser=argparse.ArgumentParser(description="Cubic source-polarized physical W5 residual only")
 parser.add_argument("--resume-state")
 parser.add_argument("--state-output")
 parser.add_argument("--expect-sha256")
 parser.add_argument("--completed-json",default="{}")
 parser.add_argument("--projectors-only",action="store_true")
 parser.add_argument("--workers",type=int,default=2)
 parser.add_argument("--held-out",type=int,default=2)
 args=parser.parse_args()
 states,coef=states_data()
 if not len(states):raise ArithmeticError("unexpected zero cubic coefficient census")
 poles=top_principal(states,coef)
 pole_vals=numerator_nodes(poles)
 Nx,Ncnt=endpoint_next(states,coef)
 J=endpoint_numerator_derivative(poles[14][1],Nx)
 k0,A,B,integers=asymptotic_from_states(states,coef)
 print("CUBIC_PHYSICAL_POLE_NODE_JSON",json.dumps({str(i):str(v) for i,v in sorted(pole_vals.items())}),flush=True)
 print("CUBIC_PHYSICAL_ENDPOINT_DERIVATIVE",str(J),flush=True)
 print("CUBIC_PHYSICAL_LEADING_EXPONENT_AND_COEFFS",6-2*k0,str(A),str(B),"integer sources",integers,flush=True)
 if args.projectors_only:sys.exit(0)
 assert args.workers>=1 and args.held_out>=1
 N=44-k0 # 58 denominator degree minus (k0−3) decay, 2 highest, 16 finite pole constraints.
 count=N+args.held_out
 def run_mode(n):
  t=monotonic()
  v=evaluate(states,coef,n)
  return n,v,monotonic()-t
 old={int(n):F(v) for n,v in json.loads(args.completed_json).items()}
 todo=[n for n in range(count) if n not in old]
 with mp.get_context("fork").Pool(processes=args.workers,maxtasksperchild=1) as pool:
  for n,v,seconds in pool.imap_unordered(run_mode,todo,chunksize=1):
   assert n not in old;old[n]=v
   print("CUBIC_PHYSICAL_EXACT_MODE",n,str(v),"seconds",round(seconds,2),"progress",len(old),flush=True)
 assert set(range(count))<=set(old)
 print("CUBIC_PHYSICAL_MODE_ARCHIVE_JSON",json.dumps({str(n):str(v) for n,v in sorted(old.items())}),flush=True)
