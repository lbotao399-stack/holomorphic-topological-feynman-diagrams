from itertools import combinations,permutations,product
from math import prod,factorial
from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
import sympy as S
import odd_three_point as otp
import sys,json


CASES=[
((0,1),(0,2),(0,3),(1,2),(1,4),(2,5),(3,4),(3,5),(4,5)),
((0,1),(0,2),(0,3),(1,4),(1,5),(2,4),(2,5),(3,4),(3,5)),
((0,1),(0,2),(1,3),(1,5),(2,4),(2,5),(3,4),(3,5),(4,5)),
((0,1),(0,5),(1,2),(1,3),(2,4),(2,5),(3,4),(3,5),(4,5)),
((0,1),(0,5),(1,2),(1,5),(2,3),(2,4),(3,4),(3,5),(4,5)),
((0,2),(0,3),(1,4),(1,5),(2,4),(2,5),(3,4),(3,5),(4,5)),
((0,2),(0,4),(1,3),(1,5),(2,4),(2,5),(3,4),(3,5),(4,5)),
((0,2),(0,5),(1,3),(1,5),(2,4),(2,5),(3,4),(3,5),(4,5)),
((0,2),(0,4),(1,4),(1,5),(2,3),(2,5),(3,4),(3,5),(4,5)),
((0,3),(0,4),(1,3),(1,5),(2,4),(2,5),(3,4),(3,5),(4,5)),
((0,3),(0,5),(1,4),(1,5),(2,4),(2,5),(3,4),(3,5),(4,5)),
((0,4),(0,5),(1,4),(1,5),(2,3),(2,4),(2,5),(3,4),(3,5)),
((0,4),(0,5),(1,4),(1,5),(2,4),(2,5),(3,4),(3,5),(4,5))]
idx=3
E=CASES[idx-1]
q=Q(15,2)
V=range(6);n=4;N=len(E);scope=tuple(range(N))
WORD=(7,)
if any(e<0 or e>=N for e in WORD):raise ValueError("invalid zero-based current word")
q=Q(15,2)+len(WORD)
twice=int(2*q)
BITS=(22+4*len(WORD)).bit_length()+1
powers=tuple(1<<(BITS*i) for i in scope)
B=S.Matrix([[int(v==a)-int(v==b) for a,b in E] for v in V if v])
@lru_cache(None)
def small_det(matrix):
 b=[list(r) for r in matrix];sg=1;d=1
 for i in range(len(b)-1):
  j=next((j for j in range(i,len(b)) if b[j][i]),None)
  if j is None:return 0
  if i!=j:b[i],b[j]=b[j],b[i];sg=-sg
  q=b[i][i]
  for j in range(i+1,len(b)):
   for k in range(i+1,len(b)):b[j][k]=(q*b[j][k]-b[j][i]*b[i][k])//d
   b[j][i]=0
  d=q
 return sg*b[-1][-1]
def complement(T):return tuple(k for k in scope if k not in T)
def det_matrix(M):return small_det(tuple(tuple(int(a) for a in row) for row in M.tolist()))
trees={}
for T in combinations(scope,5):
 if det_matrix(B[:,T]):
  trees[T]=B[:,T].inv()
T=next(iter(trees))
Q0=B[:,T].inv()
CC=[]
for e in complement(T):
 co=[0]*N;co[e]=1
 for j,v in zip(T,-Q0*B[:,e]):co[j]=int(v)
 CC.append(co)
C=S.Matrix(CC)
def Cdet(T):return det_matrix(C[:,T])
Nf={}
for e,f in combinations(scope,2):
 p={}
 for K in combinations(complement((e,f)),3):
  w=Cdet((*K,e))*Cdet((*K,f))
  if w:p[sum(powers[i] for i in K)]=w
 Nf[e,f]=p
def mult(a,b):
 c={}
 for i,x in a.items():
  for j,y in b.items():
   k=i+j;c[k]=c.get(k,0)+x*y
 return {k:v for k,v in c.items() if v}
def app(a,b,s=1):
 for k,w in b.items():a[k]=a.get(k,0)+s*w
def haf(A):
 a,b,c,d=A
 H=mult(Nf[a,b],Nf[c,d])
 app(H,mult(Nf[a,c],Nf[b,d]))
 app(H,mult(Nf[a,d],Nf[b,c]))
 return {k:v for k,v in H.items() if v}
def reduction():
 st=[(min(a,b),max(a,b),i,0) for i,(a,b) in enumerate(E)]
 rec=[]
 while len(st)>1:
  pairs=tuple(combinations(st,2))
  par=next(((a,b) for a,b in pairs if a[:2]==b[:2]),None)
  if par:
   a,b=par;k=0;u,v=a[:2]
  else:
   deg=Counter(v for e in st for v in e[:2])
   good=next((v for v,c in deg.items() if c==2),None)
   if good is None:break
   a,b=[e for e in st if good in e[:2]]
   u,v=sorted((set(a[:2])|set(b[:2]))-{good});k=1
  rank=a[3]+b[3]+(k==0)
  rec.append((k,a[2],b[2],int((a[3]+k)%2==0 and (b[3]+k)%2==0),rank))
  st.remove(a);st.remove(b);st.append((u,v,N+len(rec)-1,rank))
 return rec,st

RR,SC=reduction();Pipower=sum(e[3] for e in RR)
print('scope',idx,'edges',E,'core',SC,'Pi power',Pipower,flush=True)
@lru_cache(None)
def gam(a):
 assert a>0,(a,)
 return Q(factorial(a//2-1)) if a%2==0 else Q(factorial(a-1),4**((a-1)//2)*factorial((a-1)//2))
@lru_cache(None)
def beta(a,b):return gam(a)*gam(b)/gam(a+b)
RW=[]
for A in combinations(range(1,N),4):
 T=tuple(i for i in range(1,N) if i not in A)
 D=Cdet(A)*Cdet(T)
 if not D:continue
 H=haf(A)
 if H:RW.append((T,H,D*(-1)**sum(a>t for a in A for t in T)))
def unpack(k):return tuple((k>>(BITS*i))&((1<<BITS)-1) for i in scope)
if len(SC)==1:
 typ='SP'
 looms=0
else:
 SV=sorted({v for a,b,i,n in SC for v in (a,b)})
 SS={tuple(sorted((a,b))):i for a,b,i,n in SC}
 looms=len(SC)-len(SV)+1
 if looms==3:
  typ='K4'
  TT=((0,1),(0,2),(0,3),(1,2),(2,3),(1,3))
  choices=[]
  for p in permutations(SV):
   pp=tuple(SS[tuple(sorted((p[a],p[b])))] for a,b in TT)
   choices.append(pp)
 elif looms==4 and len(SV)==5:
  typ='W4'
  order=otp.terminal_order([e[:2] for e in SC])
  core_rows,direct=order
  asidx=[s[2] for s in SC]
  choices=None
 elif looms==4 and len(SV)==6:
  asidx=list(range(N))
  ed=set(SS)
  tri=next((A for A in combinations(SV,3) if all(e in ed for e in combinations(A,2))),None)
  if tri:
   typ='prism'
   out=tuple(v for v in SV if v not in tri)
   b=tuple(next(v for v in out if tuple(sorted((u,v))) in ed) for u in tri)
   core_rows=tuple(tuple(SS[tuple(sorted(e))] for e in combinations(Vx,2)) for Vx in (tri,b))
   direct=tuple(SS[tuple(sorted(e))] for e in zip(tri,b))
  else:
   typ='K33'
   u=SV[0]; fixed=tuple(v for v in SV if v!=u and tuple(sorted((u,v))) not in ed)+(u,)
   core_rows=tuple(tuple(SS[tuple(sorted((a,v)))] for a in fixed) for v in SV if v not in fixed)
   direct=(None,None,None)
 else:
  raise ValueError(SC)
def reduce_scalar(packed):
 a=[2*(u+1) for u in unpack(packed)];a[0]=twice*n-sum(a[1:])
 z=Q(1,4);mn=9999
 for k,i,j,power,rank in RR:
  x,y=a[i],a[j]
  if k:ax,ay=x,y;s=x+y
  else:ax,ay=twice-y,twice-x;s=x+y-twice
  mn=min(mn,ax,ay);assert ax>0 and ay>0
  z*=beta(ax,ay);a.append(s)
 if typ=='SP':
  assert a[-1]==0
  return (),z,mn
 if typ=='K4':
  k=min(tuple(a[i] for i in order) for order in choices)
  return k,z,mn
 from itertools import combinations
 pairs=tuple(combinations(range(3),2))
 key=min((tuple(a[asidx[direct[pairs.index(tuple(sorted((w[i],w[j]))))]]]
                             if direct[pairs.index(tuple(sorted((w[i],w[j]))))] is not None else 0 for i,j in pairs),
          tuple(sorted(tuple(a[asidx[row[j]]] for j in w) for row in core_rows))) for w in permutations(range(3)))
 return key,z,mn
@lru_cache(None)
def master(k):
 if typ=='SP':return (Q(1),)
 if typ=='K4':
  a=tuple(Q(v,2) for v in k)
  return otp.tetrahedron(a[:3],a[3:],q)
 d,st=k
 assert not any(v%2 for v in d) and not any(v%2 for an in st for v in an)
 aa=tuple(tuple(v//2 for v in an) for an in st);dd=tuple(v//2 for v in d)
 if typ=='prism':return otp._position_integral(aa,dd,q)
 return otp.three_terminal(aa,dd,q)


import numpy as np
BD=8
ANTI=(0,1,-1,1,-1,0)
def source(t,p2):
 # Twice B(p) + twice t*A. Here p=p2/2.
 B2=(2,2,2,p2,-2,-4-p2)
 return tuple(v+2*t*a for v,a in zip(B2,ANTI))

COL=[(t,p2) for p2 in (0,1,2) for t in (2,-2,1,-1)]
WTS=[wp*wt for wp in (1,4,1) for wt in (1,-1,-2,2)]
SRC=[source(t,p2) for t,p2 in COL]
assert all(not sum(v) for v in SRC)
Y=[[{} for _ in scope] for _ in SRC]
for tree,mat in trees.items():
 mask=sum(1<<(BD*(e-1)) for e in complement(tree) if e)
 for edge,row in zip(tree,mat.tolist()):
  for j,s in enumerate(SRC):
   v=sum(int(a)*b for a,b in zip(row,s[1:]))
   if v:Y[j][edge][mask]=v

def hprod(Y,tt):
 pieces=[]
 for e in tt:
  v=Y[e]
  if not v:return None,0
  E=np.array([tuple((c>>(BD*j))&255 for j in range(8)) for c in v],dtype=np.int64)
  pieces.append((E,list(v.values())))
 pieces.sort(key=lambda v:len(v[1]))
 bound=prod(sum(map(abs,z)) for _,z in pieces)
 assert bound*72<2**63
 nz=np.array([0],dtype=np.int64);cc=np.array([1],dtype=np.int64);n0=1
 for j,(E,weights) in enumerate(pieces,1):
  n=j+1
  idx=nz if n0==1 else sum(((nz//n0**k)%n0)*n**k for k in range(8))
  ei=E@np.array([n**i for i in range(8)],dtype=np.int64)
  P=np.zeros(n**8,dtype=np.int64)
  for e,w in zip(ei,weights):np.add.at(P,e+idx,w*cc)
  if j==5:return P,bound
  nz=np.flatnonzero(P);cc=P[nz];n0=n
 raise AssertionError("five holo factors")

P=np.zeros(8**8,dtype=np.int64);total_bound=0
for idx,(tt,Wh,k) in enumerate(RW,1):
 tt=tt+WORD
 # We average p by Simpson; its degree is <=2 after selecting t^3.
 S0=np.zeros(6**8,dtype=np.int64);b0=0
 for y,w in zip(Y,WTS):
  Q0,b=hprod(y,tt);b0+=abs(w)*b
  assert b0<2**63
  if Q0 is not None:S0+=w*Q0
  del Q0
 nz=np.flatnonzero(S0)
 if not len(nz):continue
 cw=S0[nz]
 pe=sum(((nz//6**j)%6)*8**j for j in range(8))
 holmax=[int(((nz//6**j)%6).max()) for j in range(8)]
 for a,v in Wh.items():
  z=unpack(a)
  assert all(i+j<8 for i,j in zip(z[1:],holmax))
  w=sum(i*8**j for j,i in enumerate(z[1:]))
  total_bound+=abs(k*v)*int(np.sum(np.abs(cw)))
  assert total_bound<2**63
  np.add.at(P,w+pe,(k*v)*cw)
 del S0,nz,cw,pe
 print("W4 cubic packed Wick block",idx,"of",len(RW),flush=True)

def raw_mod(P,times,mod):
 nz=np.flatnonzero(P)
 out=0
 for j in range(0,len(nz),32768):
  zz=nz[j:j+32768];v=P[zz]%mod
  for i in range(8):
   b=np.array([pow(times[i+1],u,mod) for u in range(8)],dtype=np.int64)
   v=(v*b[(zz>>(3*i))&7])%mod
  out=(out+int(v.sum()))%mod
 return out

def exact_raw(t):
 TT=S.diag(*t);U=(C*TT*C.T).det();T=TT.inv();D=(B*T*B.T).inv()
 m=T*B.T*D*B*T/2
 Y0=T*B.T*D
 v=0
 for src,w in zip(SRC,WTS):
  y=Y0*S.Matrix(src[1:])
  W=0
  for A in combinations(range(1,N),4):
   F=tuple(i for i in range(1,N) if i not in A)
   k=Cdet(A)*Cdet(F)*(-1)**sum(i>j for i in A for j in F)
   if not k:continue
   a,b,c,d=A
   H=m[a,b]*m[c,d]+m[a,c]*m[b,d]+m[a,d]*m[b,c]
   W+=k*H*prod(y[i] for i in F)*y[WORD[0]]
  v+=w*W
 return 4*v*U**7
for shift,prime in ((0,1000003),(1,1000033)):
 t=[1]+[i+shift+2 for i in range(1,9)]
 u=exact_raw(tuple(map(S.Integer,t)))
 assert u.q==1
 assert raw_mod(P,t,prime)==int(u)%prime
 print("independent raw marked cubic phase agrees modulo",prime,flush=True)
M=Counter();count=0
for code in np.flatnonzero(P):
 e=0
 for j in range(8):e|=((int(code)>>(3*j))&7)<<(BITS*(j+1))
 a,w,min_gap=reduce_scalar(e)
 M[a]+=int(P[code])*w
 count+=1
ans=[Q(0),Q(0)]
for a,w in M.items():
 if w:
  for j,v in enumerate(master(a)):ans[j]+=w*v/2304
print("W4_cubic_M7",tuple(map(str,ans)),"monomials",count,"orbits",sum(bool(v) for v in M.values()),flush=True)
print("PHYSICAL_W4_LINE_CUBIC_PI3_PI5",tuple(map(str,(F*2/3 for F in ans))),flush=True)
