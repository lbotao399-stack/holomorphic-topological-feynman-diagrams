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
from fractions import Fraction as F
from math import factorial,comb,prod
from functools import lru_cache
from time import monotonic
import sys
import gutil,halfq
def pref_shift(a,b,q):
 m=len(a)
 G=halfq.gamma(q);r=F(2)**(m-1)/G[0]**m;p=-m*G[1]
 for x in a+b:
  g,k=halfq.gamma(q-x);r*=g;p+=k
 return r,p
def mode_num(a,b,q,n):
 q=F(q);a=tuple(map(F,a));b=tuple(map(F,b))
 mm=len(a);lam=q-1
 j=next((i for i,t in enumerate(a) if t.denominator==2),0)
 a=a[j:]+a[:j];b=b[j:]+b[:j]
 beta=[q-x for x in b]
 x=n+lam
 def rf(y,r):return prod(y+i for i in range(r))
 opts=[]
 for e in range(mm):
  k=int(b[e])-1
  A=x*rf(lam-k,k+1)/lam
  opts.append({2*j:A*(-1)**j*comb(k,j)/rf(x+j-k,k+1) for j in range(k+1)})
 @lru_cache(None)
 def I(lo,hi,s,u,v):
  if s==-1:c=2*sum(a[lo:hi+1])-2*sum(beta[lo:hi])
  else:c=2*sum(beta[lo-1:hi+1])-2*sum(a[lo:hi+1])
  den=2*n+u+v+c
  assert den>0,(a,b,n,lo,hi,s,u,v,den)
  val=F(0)
  for j in range(lo,hi+1):
   A=sum(w*I(lo,j-1,s,u,h) for h,w in opts[j-1].items()) if j>lo else F(1)
   B=sum(w*I(j+1,hi,s,h,v) for h,w in opts[j].items()) if j<hi else F(1)
   val+=A*B
  return val/den
 @lru_cache(None)
 def tail(lo,s,u):
  if lo==mm:return F(1)
  return sum(w*I(lo,j,s,u,h)*tail(j+1,-s,h) for j in range(lo,mm) for h,w in opts[j].items())
 Z=sum(w*(tail(1,1,h)+tail(1,-1,h)) for h,w in opts[0].items())
 k=int(2*lam)
 return Z*prod(n+j for j in range(1,k))/factorial(k-1)*(lam/x)**(mm-1)
def multiply(p,q,upto=None):
 n=len(p)+len(q)-1
 if upto is not None:n=min(n,upto)
 w=[F(0)]*n
 for i,u in enumerate(p):
  if not u:continue
  for j,v in enumerate(q[:max(0,n-i)]):w[i+j]+=u*v
 return w
def inverse(a,k):
 b=[1/a[0]]
 for i in range(1,k):
  b.append(-sum(a[j]*b[i-j] for j in range(1,i+1) if j<len(a))/a[0])
 return b
def horner_at(a,y,k):
 c=[F(0)]*k
 for v in reversed(a):
  for j in reversed(range(1,k)):c[j]=c[j]*y+c[j-1]
  c[0]=c[0]*y+v
 return c
def hz(u,k):
 # rationals plus the relevant ordinary-zeta coefficient; for k=1 omit
 # common divergent harmonic term and its fractional-class log-2 term.
 assert u>0 and u.denominator in (1,2)
 if u.denominator==1:return -sum(F(1,j**k) for j in range(1,int(u))),1
 return -sum(1/F(2*j+1,2)**k for j in range(int(u-F(1,2)))),2**k-1
def kern(a,t,lam,K):
 Z=[F(0)]*(K+1)
 if not a:
  u,c=hz(lam,2*t);Z[0]=u;Z[t]=c
  return Z
 for k in range(1,t+1):
  w=F((-1)**(t-k)*comb(2*t-k-1,t-k),1)/(2*a)**(2*t-k)
  p,h=hz(lam-a,k);r,j=hz(lam+a,k)
  Z[0]+=w*(p+(-1)**k*r)
  if k%2:
   assert h==j
  else:Z[k//2]+=w*(h+j)
 return Z
def template(lam,m):
 d=m-1;I=d//2
 poles={F(0):(d+I)//2}
 for i in range(1,int(2*lam)):
  poles[F(i,2)]=d if i%2 else m+I
 return poles
@lru_cache(None)
def quadrature(q,m):
 lam=q-1;poles=template(lam,m);L=sum(poles.values())
 K=max([(m-1)//2,*[k//2 if a else k for a,k in poles.items()]])
 nodes=[(lam+n)**2 for n in range(L)]
 S0=[F(1)]
 for y in nodes:S0=multiply(S0,[-y,F(1)])
 data=[]
 for a,k in poles.items():
  y0=a*a
  U=[F(1)]
  for b,r in poles.items():
   if a==b:continue
   dd=y0-b*b
   U=multiply(U,[comb(r,i)*dd**(r-i) for i in range(min(k-1,r)+1)],k)
  invU=inverse(U,k)
  basis=[kern(a,t,lam,K) for t in range(1,k+1)]
  data.append((y0,k,invU,basis))
 W=[]
 for j,y in enumerate(nodes):
  # exact synthetic division by y−y_j
  Y=[F(0)]*L;Y[-1]=S0[-1]
  for k in reversed(range(L-1)):Y[k]=S0[k+1]+y*Y[k+1]
  assert S0[0]+y*Y[0]==0
  M=prod((y-a*a)**k for a,k in poles.items())/prod(y-z for z in nodes if z!=y)
  ww=[F(0)]*(K+1)
  for y0,k,invU,basis in data:
   ss=multiply(horner_at(Y,y0,k),invU,k)
   for i,c in enumerate(ss):
    if not c:continue
    for z,v in enumerate(basis[k-i-1]):
     if v:ww[z]+=c*v
  W.append(tuple(x*M for x in ww))
 return tuple(W)
def ans(a,b,q):
 a=tuple(map(F,a));b=tuple(map(F,b));q=F(q)
 mm=len(a);assert mm==len(b) and all(t.denominator==1 for t in b)
 E=tuple([(0,i) for i in range(1,mm+1)]+[(i,i%mm+1) for i in range(1,mm+1)])
 assert gutil.convergent(E,a+b,q)
 W=quadrature(q,mm)
 Z=[F(0)]*len(W[0])
 for n,ww in enumerate(W):
  f=mode_num(a,b,q,n)
  for j,c in enumerate(ww):Z[j]+=f*c
 norm,degree=pref_shift(a,b,q)
 return degree,tuple(v*norm for v in Z)
from fractions import Fraction as F
from math import lcm,factorial,prod
from time import monotonic
import numpy as np
from functools import lru_cache
lam=F(15,2);Q2=17;L=8
def closed_b(n,k,j):
 from math import comb
 x=n+lam
 return x*prod(lam-i for i in range(1,k+1))*((-1)**j)*comb(k,j)/prod(x+j-k+i for i in range(k+1))
def integer_modal_tables(n,max_c):
 data=[[closed_b(n,k,j) if j<=k else F(0) for j in range(8)] for k in range(8)]
 S=lcm(*(v.denominator for row in data for v in row))
 B=np.array([[int(S*w) for w in row] for row in data],dtype=object)
 T=lcm(*(2*n+c for c in range(1,max_c+1)))
 D=np.array([0]+[T//(2*n+c) for c in range(1,max_c+1)],dtype=object)
 return S,T,B,D
def integer_pref(st,coef):
 da=st[:,0].astype(np.int64);a1=st[:,1:10].astype(np.int64)
 # Gamma half numerator odd double factorials; lose 2^k per half gamma.
 H=np.array([prod(range(1,2*(8-i),2)) for i in range(9)],dtype=object)
 B=np.array([factorial((17-i)//2-1) if i%2 and i<17 else 0 for i in range(18)],dtype=object)
 shifts=40-np.sum(8-a1,axis=1)
 assert shifts.min()>=0 and shifts.max()<=40
 w=coef.astype(object)*16*B[da]*np.left_shift(1,shifts).astype(object)
 for i in range(9):w*=H[a1[:,i]]
 return w,480*prod(range(1,16,2))**5
def exact_cached_mode(st,coef,n,ix,chunk=2048,tensors=2):
 invs,reps=ix
 W,S0=integer_pref(st,coef)
 R=st[:,5:10].astype(np.int16);beta=Q2-2*R
 alpha=2*st[:,1:5].astype(np.int16)
 max_c=0
 for s in (-1,1):
  for l in range(1,5):
   for h in range(l,5):
    x=np.sum(alpha[:,l-1:h],axis=1)
    y=np.sum(beta[:,l:h] if s<0 else beta[:,l-1:h+1],axis=1)
    z=(x-y)*(-s)+2*(R[:,l-1]+R[:,h]-2)
    max_c=max(max_c,int(np.max(z)))
 # Some padded (zero-B) exponents are never used, but reserve range to
 # index them without branches.
 N,T,BT,den=integer_modal_tables(n,max(max_c,100))
 UV=2*(np.arange(8).reshape((1,8,1))+np.arange(8).reshape((1,1,8)))
 J={}
 def calc_d(ids,sg,l,h):
  u=np.sum(alpha[ids,l-1:h],axis=1)
  v=np.sum(beta[ids,l:h] if sg<0 else beta[ids,l-1:h+1],axis=1)
  return (u-v)*(-sg)
 def gather(sg,l,h,ids):
  key=sg,l,h
  return J[key][invs[key][ids]]
 def Lvec(G,V):return np.sum(G*V[:,None,:],axis=2)
 def Rvec(G,V):return np.sum(G*V[:,:,None],axis=1)
 for ll in range(1,tensors+1):
  for l in range(1,6-ll):
   h=l+ll-1
   for sg in (-1,1):
    ref=sg,l,h
    kr=reps[ref]
    M=np.empty((len(kr),8,8),dtype=object)
    for i0 in range(0,len(kr),chunk):
     rr=slice(i0,i0+chunk);ids=kr[rr]
     G=np.zeros((len(ids),8,8),dtype=object)
     for j in range(l,h+1):
      a=np.ones((1,1,1),dtype=object) if j==l else Lvec(gather(sg,l,j-1,ids),BT[R[ids,j-1]-1])[:,:,None]
      b=np.ones((1,1,1),dtype=object) if j==h else Rvec(gather(sg,j+1,h,ids),BT[R[ids,j]-1])[:,None,:]
      G+=a*b
     D0=calc_d(ids,sg,l,h)
     assert D0.min()>0 and D0.max()+28<len(den)
     M[rr]=G*den[D0[:,None,None]+UV]
    J[ref]=M
 total=0
 for lo in range(0,len(st),chunk):
  ids=np.arange(lo,min(lo+chunk,len(st)),dtype=np.int32)
  Bv=BT[R[ids]-1];temp={}
  def get(sg,l,h):
   k=(sg,l,h)
   if h-l+1<=tensors:return gather(sg,l,h,ids)
   if k in temp:return temp[k]
   G=np.zeros((len(ids),8,8),dtype=object)
   for j in range(l,h+1):
    x=np.ones((1,1,1),dtype=object) if j==l else Lvec(get(sg,l,j-1),Bv[:,j-1,:])[:,:,None]
    y=np.ones((1,1,1),dtype=object) if j==h else Rvec(get(sg,j+1,h),Bv[:,j,:])[:,None,:]
    G+=x*y
   D0=calc_d(ids,sg,l,h)
   temp[k]=G*den[D0[:,None,None]+UV]
   return temp[k]
  FF={(1,5):np.ones((len(ids),8),dtype=object),(-1,5):np.ones((len(ids),8),dtype=object)}
  for l in range(4,0,-1):
   for sg in(-1,1):
    V=np.zeros((len(ids),8),dtype=object)
    for h in range(l,5):
     inner=Bv[:,h,:]*FF[(-sg,h+1)]
     V+=np.sum(get(sg,l,h)*inner[:,None,:],axis=2)
    FF[sg,l]=V
  Z=np.sum(Bv[:,0,:]*(FF[(1,1)]+FF[(-1,1)]),axis=1)
  total+=sum(Z*W[ids])
 x=n+lam
 angular=F(prod(n+j for j in range(1,15)),factorial(14))*(lam/x)**4
 return F(total,N**5*T**4*S0)*angular
def group_b_specs(st):
 b=st[:,5:10].astype(np.int64)
 keys=b@np.array([16**j for j in range(5)],dtype=np.int64)
 order=np.argsort(keys,kind='stable')
 p=keys[order]
 cuts=np.r_[0,np.flatnonzero(np.diff(p))+1,len(p)]
 return tuple(order[a:b] for a,b in zip(cuts,cuts[1:]))
def exact_group_mode(st,coef,n,G):
 S0=480*prod(range(1,16,2))**5
 # Bound is generous enough for any adopted strict q=17/2 weight with
 # |interval|<=4 and that interval's boundary shifts 0..14.
 N,T,BT,D=integer_modal_tables(n,128)
 partial=0
 for ids in G:
  X=st[ids]
  rr=list(map(int,X[0,5:10]));beta=np.array([17-2*j for j in rr],dtype=np.int16)
  a=2*X[:,1:5].astype(np.int16)
  bs=[BT[k-1,:k] for k in rr]
  J={}
  Lf={};Rf={}
  for nn in range(1,5):
   for l in range(1,6-nn):
    h=l+nn-1
    u=np.arange(rr[l-1]).reshape((1,-1,1));v=np.arange(rr[h]).reshape((1,1,-1))
    UV=2*(u+v)
    A=np.sum(a[:,l-1:h],axis=1)
    for s in(-1,1):
     k=s,l,h
     val=np.zeros((len(ids),rr[l-1],rr[h]),dtype=object)
     for j in range(l,h+1):
      L=np.ones((1,1,1),dtype=object) if j==l else Lf[s,l,j-1][:,:,None]
      R0=np.ones((1,1,1),dtype=object) if j==h else Rf[s,j+1,h][:,None,:]
      val+=L*R0
     if s<0:c=A-int(np.sum(beta[l:h]))
     else:c=int(np.sum(beta[l-1:h+1]))-A
     assert c.min()>0 and c.max()+UV.max()<len(D)
     val*=D[c[:,None,None]+UV]
     J[k]=val
     Lf[k]=np.sum(val*bs[h][None,None,:],axis=2)
     Rf[k]=np.sum(val*bs[l-1][None,:,None],axis=1)
  F0={(1,5):np.ones((1,rr[4]),dtype=object),(-1,5):np.ones((1,rr[4]),dtype=object)}
  for l in range(4,0,-1):
   for s in(-1,1):
    z=np.zeros((len(ids),rr[l-1]),dtype=object)
    for h in range(l,5):
     z+=np.sum(J[s,l,h]*(F0[-s,h+1]*bs[h][None,:])[:,None,:],axis=2)
    F0[s,l]=z
  Z=np.sum((F0[1,1]+F0[-1,1])*bs[0][None,:],axis=1)
  wg,_=integer_pref(X,coef[ids])
  partial+=sum(Z*wg)
 x=n+lam
 angular=F(prod(n+j for j in range(1,15)),factorial(14))*(lam/x)**4
 return F(partial,N**5*T**4*S0)*angular

import multiprocessing as mp
# A contiguous conservative union of possible integer offsets by parity and interval.
RR=states[:,5:10].astype(np.int16)
AA=2*states[:,1:5].astype(np.int16)
BB=17-2*RR
possible=set()
for sg in(-1,1):
 for l in range(1,5):
  for h in range(l,5):
   x=np.sum(AA[:,l-1:h],axis=1)
   y=np.sum(BB[:,l:h] if sg<0 else BB[:,l-1:h+1],axis=1)
   z=(x-y)*(-sg)
   lo=int(z.min());hi=int((z+2*(RR[:,l-1]+RR[:,h]-2)).max())
   assert np.all((z-lo)%2==0)
   possible.update(range(lo,hi+1,2))
assert min(possible)>0 and max(possible)<128
del RR,AA,BB
print('global exact harmonic radial offsets',sorted(possible),flush=True)
def integer_modal_tables(n,max_c):
 data=[[closed_b(n,k,j) if j<=k else F(0) for j in range(8)] for k in range(8)]
 S=lcm(*(v.denominator for row in data for v in row))
 B=np.array([[int(S*w) for w in row] for row in data],dtype=object)
 T=lcm(*(2*n+c for c in possible))
 D=np.array([T//(2*n+c) if c in possible else 0 for c in range(max_c+1)],dtype=object)
 return S,T,B,D
start=monotonic()
G=group_b_specs(states)
G=tuple(ids[i:i+1024] for ids in G for i in range(0,len(ids),1024))
QT=quadrature(F(17,2),5)
print('global weighted exact grouped state preparation',len(G),'groups',len(states),'states','elapsed',monotonic()-start,'RSS',rss(),flush=True)
def MODE(n):
 t=monotonic()
 v=exact_group_mode(states,coef,n,G)
 return n,v,monotonic()-t
import argparse,json
argp=argparse.ArgumentParser()
argp.add_argument('--workers',type=int,default=4)
argp.add_argument('--completed-json',default='{}',
                  help='mode index to exact Fraction string, from previous verified run')
args=argp.parse_args()
seen={int(n):F(v) for n,v in json.loads(args.completed_json).items()}
assert set(seen)<=set(range(len(QT))) and args.workers>0
current=[F(0)]*len(QT[0]);sx=set(seen)
for n,v in seen.items():
 for j,w in enumerate(QT[n]):current[j]+=v*w
print('verified supplied completed modes',sorted(sx),flush=True)
with mp.get_context('fork').Pool(processes=args.workers,maxtasksperchild=1) as pool:
 for n,v,elapsed in pool.imap_unordered(MODE,[j for j in range(len(QT)) if j not in sx],chunksize=1):
  assert n not in sx
  sx.add(n)
  print('GLOBAL_EXACT_HARMONIC_MODE',n,str(v),'seconds',round(elapsed,2),'progress',len(sx),flush=True)
  for j,w in enumerate(QT[n]):current[j]+=v*w
assert len(sx)==80
print('GLOBAL_ORIGINAL_W5_FINITE_DIFFERENCE_EXACT_PI3_ZETA_BASIS',tuple(map(str,current)),flush=True)
globalK=[current[0]-F(353207,102060),current[1]+6*F(2047,6048),*current[2:]]
print('GLOBAL_ORIGINAL_SIX_LOOP_EXACT_PI3_ZETA_BASIS',tuple(map(str,globalK)),flush=True)

