from itertools import combinations,product
from collections import Counter,defaultdict
import numpy as np
BASE=13
E=((0,1),(0,2),(0,3),(1,2),(1,4),(2,5),(3,4),(3,5),(4,5))
m=5
U0orig=[i for i in range(9) if i!=m]
basis=[]
for i,j in E:
 b=np.zeros(5,dtype=np.int64)
 if i<5:b[i]=1
 if j<5:b[j]=-1
 basis.append(b)
basis+=[basis[1]+basis[5],basis[3]+basis[5]]
forest=[]
for S in combinations(range(9),4):
 cs=[set([i]) for i in range(6)]
 lab=list(range(6))
 for ee in S:
  i,j=E[ee];a,b=lab[i],lab[j]
  if a==b:break
  cs[a]|=cs[b]
  for v in cs[b]:lab[v]=a
  cs[b].clear()
 else:
  cc=[H for H in cs if H and 5 not in H]
  assert len(cc)==1
  cut=np.array([int(i in cc[0]) for i in range(5)])
  vals=[int(b@cut) for b in basis]
  mon=sum(BASE**i for i in range(9) if i not in S)
  forest.append((vals,mon))
pol={}
sh=lambda i: BASE**i if i<9 else 0
for i in range(11):
 for j in range(i,11):
  po={u:v[i]*v[j] for v,u in forest if v[i]*v[j]}
  fact=sh(i)+(sh(j) if j!=i else 0)
  pol[i,j]={u-fact:c for u,c in po.items()}
def pairs(T):
 if not T:
  yield ()
  return
 a,U=T[0],T[1:]
 for i,b in enumerate(U):
  for P in pairs(U[:i]+U[i+1:]):
   yield (tuple(sorted((a,b))),)+P
from functools import lru_cache
import ctypes as ct,os,subprocess
src=r"""
#include <stdint.h>
#include <string.h>
static inline uint64_t hash(uint64_t x) {
 x ^= x >> 30; x *= 0xbf58476d1ce4e5b9ULL; x ^= x >> 27; x *= 0x94d049bb133111ebULL; x ^= x >> 31;
 return x;
}
int mul(int nx,const int64_t *x,const int64_t *a,int ny,const int64_t *y,const int64_t *b,
        int cap,int64_t *keys,int64_t *vals,int64_t *seen,int64_t *outx,int64_t *outa) {
 memset(keys,255,8*cap);
 int ct=0; const uint64_t mask=cap-1;
 for(int i=0;i<nx;i++) {
  int64_t xi=x[i];int64_t ai=a[i];
  for(int j=0;j<ny;j++) {
   int64_t z=xi+y[j];uint64_t k=hash(z)&mask;
   while(keys[k] != -1 && keys[k] != z) k=(k+1)&mask;
   if(keys[k]==-1) {
    if(ct==cap*3/4) return -1;
    keys[k]=z;vals[k]=ai*b[j];seen[ct++]=k;
   } else vals[k]+=ai*b[j];
  }
 }
 int n=0;
 for(int i=0;i<ct;i++) {
  int k=seen[i];if(vals[k]) {outx[n]=keys[k];outa[n++]=vals[k];}
 }
 return n;
}

void init(int cap,int64_t *keys,int64_t *ct){memset(keys,255,8*cap);ct[0]=0;}
int acc(int nx,const int64_t *x,const int64_t *a,int ny,const int64_t *y,const int64_t *b,
         int64_t shift,int64_t mult,int cap,int64_t *keys,int64_t *vals,int64_t *seen,int64_t *ct0) {
 int ct=ct0[0];const uint64_t mask=cap-1;
 for(int i=0;i<nx;i++) {
  int64_t xi=x[i]+shift,ai=mult*a[i];
  for(int j=0;j<ny;j++) {
   int64_t z=xi+y[j];uint64_t k=hash(z)&mask;
   while(keys[k] != -1 && keys[k] != z) k=(k+1)&mask;
   if(keys[k]==-1) {
    if(ct==cap*3/4) return -1;
    keys[k]=z;vals[k]=ai*b[j];seen[ct++]=k;
   } else vals[k]+=ai*b[j];
  }
 }
 ct0[0]=ct; return 0;
}
"""
o=os.memfd_create("prism.o",0); d=os.memfd_create("prism.so",0)
a0=subprocess.run(["gcc","-fPIC","-O3","-x","c","-S","-o","-","-"],input=src.encode(),check=True,capture_output=True).stdout
subprocess.run(["as","-o",f"/proc/self/fd/{o}","-"],input=a0,pass_fds=(o,),check=True)
subprocess.run(["ld","-shared","-o",f"/proc/self/fd/{d}",f"/proc/self/fd/{o}"],pass_fds=(o,d),check=True)
C=ct.CDLL(f"/proc/self/fd/{d}")
p32=np.ctypeslib.ndpointer(dtype=np.int64,flags='C_CONTIGUOUS');p64=np.ctypeslib.ndpointer(dtype=np.int64,flags='C_CONTIGUOUS')
C.mul.argtypes=[ct.c_int,p32,p64,ct.c_int,p32,p64,ct.c_int,p32,p64,p32,p32,p64]
C.init.argtypes=[ct.c_int,p64,p64];C.init.restype=None
C.acc.argtypes=[ct.c_int,p64,p64,ct.c_int,p64,p64,ct.c_int64,ct.c_int64,ct.c_int,p64,p64,p64,p64];C.acc.restype=ct.c_int
class Acc:
 def __init__(self,cap):
    self.cap=cap;self.k=np.empty(cap,np.int64);self.v=np.empty(cap,np.int64);self.s=np.empty(cap,np.int64);self.n=np.zeros(1,np.int64)
    C.init(cap,self.k,self.n)
 def acc(self,A,B,shift=0,m=1):
    x,a=A;y,b=B
    ret=C.acc(len(x),x,a,len(y),y,b,shift,m,self.cap,self.k,self.v,self.s,self.n)
    if ret:raise MemoryError(self.cap)
 def get(self):
    I=self.s[:self.n[0]];q=self.v[I];nz=q!=0
    return self.k[I][nz],q[nz]
@lru_cache(maxsize=6)
def work(cap):
 return (np.empty(cap,np.int64),np.empty(cap,np.int64),np.empty(cap,np.int64),
         np.empty(cap,np.int64),np.empty(cap,np.int64))
def pack(po):
 it=sorted(po.items())
 return np.array([a for a,b in it],dtype=np.int64),np.array([b for a,b in it],dtype=np.int64)
def mul(A,B):
 x,a=A;y,b=B;cap=1
 guess=max(128,min(len(x)*len(y)*2,8*max(len(x),len(y)),1<<21))
 while cap<guess:cap*=2
 while True:
  K,V,seen,ox,oa=work(cap)
  n=C.mul(len(x),x,a,len(y),y,b,cap,K,V,seen,ox,oa)
  if n>=0:return ox[:n].copy(),oa[:n].copy()
  cap*=2
@lru_cache(maxsize=400)
def small(T):
 if len(T)==1:return pack(pol[T[0]])
 return mul(small(T[:-1]),small(T[-1:]))
def prefix(T):
 if len(T)<=5:return small(T)
 return mul(prefix(T[:-1]),small(T[-1:]))
from heapq import heapify,heappop,heappush
U=[]
for S in combinations(range(9),5):
 A=np.array([basis[i] for i in S])
 if round(np.linalg.det(A))!=0:U.append(sum(BASE**i for i in range(9) if i not in S))
lead=max(U);ld=[(lead//BASE**i)%BASE for i in range(9)]
def divide(N):
 rem=N.copy();Q={}; heap=[-k for k in rem];heapify(heap)
 qstep=0
 while heap:
    k=-heappop(heap)
    y=rem.get(k,0)
    if not y:continue
    if any(k//BASE**i%BASE<ld[i] for i in range(9)):
       return None,qstep,k,y
    d=k-lead
    Q[d]=y
    for f in U:
       j=d+f;r=rem.get(j)
       if r is None:heappush(heap,-j);r=0
       rem[j]=r-y
    qstep+=1
 return Q,qstep,0,0

from math import prod
U0=np.array([k for k in U if k//BASE**m%BASE==0],dtype=np.int64);U0=U0,np.ones(len(U0),np.int64)
def collect(k0):
 terms=Counter()
 for Du in combinations(U0orig,4):
    Db=tuple(e for e in U0orig if e not in Du)
    A=np.zeros((10,10),dtype=np.int64);row=0
    for e,b in enumerate(basis[:9]):
      if e==m:
        A[row,::2]=b;A[row+1,1::2]=b;row+=2
      elif e in Du:A[row,1::2]=b;row+=1
      else:A[row,::2]=b;row+=1
    s=round(np.linalg.det(A))
    if not s:continue
    for H_A in Du:
      p0=[tuple(sorted((10,e))) if e==H_A else tuple(sorted((9,e))) for e in Du]
      for S in combinations(Db,2*k0):
        cross=tuple(tuple(sorted((m,e))) for e in S)
        for rem in pairs(tuple(e for e in Db if e not in S)):
          terms[tuple(sorted(tuple(p0)+cross+rem))]+=s
 terms={T:c for T,c in terms.items() if c and all(pol[k] for k in T)}
 norm=sum(abs(c)*prod(sum(abs(w) for w in pol[p].values()) for p in T) for T,c in terms.items())
 assert norm<2**63
 print('BASIS_POL_TERMS',k0,len(terms),'norm bound',norm,flush=True)
 z=Acc(1<<23)
 for i,(T,c) in enumerate(sorted(terms.items())):
    T=tuple(sorted(T,key=lambda j:(len(pol[j]),j)))
    shift=sum(sh(i)+(sh(j) if i!=j else 0) for i,j in T)
    z.acc(prefix(T[:-1]),small((T[-1],)),shift,c)
    if i%100==0:print('COLLECT BASIS',k0,i,z.n[0],flush=True)
 x,a=z.get()
 assert np.all(sum(x//BASE**i%BASE for i in range(9))==5*(6+k0))
 P={int(q):int(w) for q,w in zip(x,a)}
 for i in range(3):
    P,steps,o,v=divide(P)
    assert P is not None,(k0,i,o,v)
    print('DIV BASIS',k0,i,len(P),flush=True)
 xx,yy=pack(P)
 assert np.min(xx//BASE**m%BASE)>=k0
 xx=xx-k0*BASE**m
 assert np.all(sum(xx//BASE**i%BASE for i in range(9))==18+4*k0)
 return xx,yy
P=[collect(k) for k in range(3)]
import sys,time,hashlib,json
sys.path.insert(0,"htk-replay/explore/circuit-general/cores")
import odd_three_point as solver
import cores,gutil
from itertools import permutations
from fractions import Fraction as R
oo=(0,1,3,6,7,8,2,4,5)
pp=list(combinations(range(3),2));perms=[]
for p in permutations(range(3)):
 rm=tuple(pp.index(tuple(sorted((p[i],p[j])))) for i,j in pp)
 for f in (0,1):
  rr=tuple(p)+tuple(3+i for i in p)
  if f:rr=rr[3:]+rr[:3]
  perms.append(rr+tuple(6+i for i in rm))
Kweight=BASE**np.arange(9)
def compress(x,a):
 s=np.argsort(x);x=x[s];a=a[s]
 k=np.r_[0,np.where(x[1:]!=x[:-1])[0]+1]
 v=np.add.reduceat(a,k);nz=v!=0
 return x[k][nz],v[nz]
def norm(A):return sum(abs(int(y)) for y in A[1])
parts={}
Mom=[]
for a0 in range(5):
 for k0 in sorted(parts):
  assert norm(parts[k0])*len(U0[0])<2**63
  parts[k0]=mul(parts[k0],U0)
 if a0<3:parts[a0]=P[a0]
 coeff=(1,2*a0,4*a0*(a0-1))
 assert sum(abs(coeff[k])*norm(parts[k]) for k in parts)<2**63
 x,a=compress(np.concatenate([p[0] for p in parts.values()]),np.concatenate([coeff[k]*p[1] for k,p in parts.items()]))
 K=np.stack([x//BASE**i%BASE for i in range(9)],axis=1)
 assert np.all(K.sum(axis=1)==18+4*a0) and K.min()>=1
 dig0=hashlib.sha256(json.dumps([[list(map(int,row)),int(v)] for row,v in sorted(zip(map(tuple,K),a))],separators=(",",":")).encode()).hexdigest()
 KK=K[:,oo]
 can=np.min(np.stack([KK[:,j]@Kweight for j in perms]),axis=0)
 c,aa=compress(can,a)
 print('MOMENT_REDUCED',a0,len(x),len(c),dig0,flush=True)
 q=R(9,2)+a0;out=[R(0),R(0)]
 for nn,(key,v) in enumerate(zip(c,aa)):
    ps=tuple(int(key//BASE**i%BASE) for i in range(9))
    assert gutil.convergent(cores.PRISM,ps,q),(a0,nn,ps)
    f=solver.integrate("prism",ps,q)
    for j in range(2):out[j]+=int(v)*f[j]
    if nn%5000==0:print('MOMENT_SOLVE',a0,nn,[float(k) for k in out],flush=True)
 Mom.append(tuple(-x/(2*(2*a0+1)) for x in out))
 print('MOMENT_EXACT',a0,Mom[-1], 'float',float(Mom[-1][0])+np.pi**2*float(Mom[-1][1]),flush=True)
 if a0==0:assert Mom[-1]==(R(2,63),R(1,560))

import sympy as sp
G=sp.Matrix(4,4,lambda i,j:sp.Rational(1,2*(i+j)+1))
p=[]
for j in range(2):
 p.append(list(G.inv()*sp.Matrix([sp.Rational(a[j]) for a in Mom[:4]])))
assert Mom[4]==tuple(sum(p[k][j]/(9+2*j) for j in range(4)) for k in range(2))
print('NORMAL_POLY_CHANNELS',p,flush=True)
