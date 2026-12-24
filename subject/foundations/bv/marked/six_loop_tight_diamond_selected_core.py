from itertools import combinations, permutations, product
from collections import Counter
import numpy as np, sys, json, hashlib
from fractions import Fraction as R
from math import prod,factorial
BASE=13
K={5:("01,05,12,16,25,27,56,57,67",((0,1),(0,1),(0,2),(1,2),(0,3),(2,3),(1,4),(3,4),(2,4)),(0,4)),
   13:("01,02,13,17,26,27,36,37,67",((0,1),(0,1),(0,2),(1,2),(0,3),(1,3),(0,4),(2,4),(3,4)),(1,4))}
case=int(sys.argv[1]);word=sys.argv[2]
Ee,du,starsidx=K[case];E=tuple(tuple(map(int,e)) for e in Ee.split(","))
V=sorted(set(sum(E,())));root=V[-1];V=V[:-1]
m=8
basis=[np.array([int(i==a)-int(i==b) for i in V]) for a,b in E]
Ssrc=tuple(9+V.index(int(j)) for j in word)
for i in range(5):basis.append(np.eye(5,dtype=np.int64)[i])
forest=[]
for S in combinations(range(9),4):
 cs={v:{v} for v in V+[root]}
 for e in S:
    i,j=E[e];a,b=cs[i],cs[j]
    if a==b:break
    for v in a|b:cs[v]=a|b
 else:
  Q=next(a for a in cs.values() if root not in a)
  cut=np.array([int(i in Q) for i in V])
  vals=[int(b@cut) for b in basis]
  forest.append((vals,sum(BASE**i for i in range(9) if i not in S)))
sh=lambda i:BASE**i if i<9 else 0
pol={}
for i in range(len(basis)):
 for j in range(i,len(basis)):
  fact=sh(i)+(sh(j) if j!=i else 0)
  pol[i,j]={u-fact:v[i]*v[j] for v,u in forest if v[i]*v[j]}
def pairs(T):
 if not T:
  yield ();return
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
 for Du in combinations(tuple(j for j in range(9) if j!=m),4):
    Db=tuple(e for e in range(9) if e!=m and e not in Du)
    A=np.zeros((10,10),dtype=np.int64);row=0
    for e,b in enumerate(basis[:9]):
      if e==m:
        A[row,::2]=b;A[row+1,1::2]=b;row+=2
      elif e in Du:A[row,1::2]=b;row+=1
      else:A[row,::2]=b;row+=1
    s=round(np.linalg.det(A))
    if not s:continue
    for S0 in sorted(set(permutations(Ssrc))):
      p0=[tuple(sorted((a,e))) for a,e in zip(S0,Du)]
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
P=[collect(k) for k in range(2)]

from pathlib import Path
for parent in Path(__file__).resolve().parents:
    solver_directory = parent / "explore/circuit-general/cores"
    if (solver_directory / "odd_three_point.py").is_file():
        sys.path.insert(0, str(solver_directory))
        break
else:
    raise RuntimeError("Run from a checkout of holomorphic-topological-feynman-diagrams")
import odd_three_point as solver,gutil
Gdual=list(dict.fromkeys(du));du0={e:i for i,e in enumerate(Gdual)}
length=len(Gdual)
assert length==8 and du[0]==du[1] and len(set(du))==8
terminals=[u for u in range(5) if u not in starsidx]
pairsT=list(combinations(terminals,2))
directidx=tuple(du0[ee] if ee in du0 else -1 for ee in pairsT)
rowsidx=[tuple(du0[tuple(sorted((a,v)))] for v in terminals) for a in starsidx]
AUTO=[]
for q in permutations(range(5)):
 try: inds=tuple(du0[tuple(sorted((q[i],q[j])))] for i,j in Gdual)
 except KeyError:continue
 AUTO.append(inds)
assert AUTO
gamma=lambda x:factorial(int(x)-1)
def comp(xx,aa):
 o=np.argsort(xx);xx=xx[o];aa=aa[o]
 k=np.r_[0,np.where(xx[1:]!=xx[:-1])[0]+1]
 b=np.add.reduceat(aa,k);i=b!=0
 return xx[k][i],b[i]
MOM=[]
for a0 in (0,1):
 if a0==0:x,a=P[0]
 else:
   x,a=mul(P[0],U0)
   x,a=comp(np.r_[x,P[1][0]],np.r_[a,2*P[1][1]])
 W=Counter()
 for xx,v in zip(x,a):
    ps=[int(xx//BASE**i%BASE) for i in range(9)]
    assert min(ps)>0 and sum(ps)==18+4*a0
    b=R(gamma(ps[0])*gamma(ps[1]),gamma(ps[0]+ps[1]))
    ps[1]+=ps[0];ps=tuple(ps[1:])
    key=min(tuple(ps[i] for i in q) for q in AUTO)
    W[key]+=int(v)*b
 W={p:v for p,v in W.items() if v}
 print('CORE_ORBITS',case,word,a0,len(x),len(W),len(AUTO),flush=True)
 q=R(9,2)+a0;out=[R(0),R(0)]
 for nn,(ps,v) in enumerate(sorted(W.items())):
    assert gutil.convergent(tuple(Gdual),tuple(q-a for a in ps),q),(case,word,a0,ps)
    S=tuple(tuple(ps[j] for j in row) for row in rowsidx)
    D=tuple(ps[j] if j>=0 else 0 for j in directidx)
    z=solver._position_integral(S,D,q)
    for k in range(2):out[k]+=v*z[k]
    if nn%10000==0:print('CORE_SOLVE',nn,flush=True)
 fac=R(prod(factorial(word.count(c)) for c in set(word)),2*(2*a0+1))
 MOM.append(tuple(v*fac for v in out))
 print('CORE_MOMENT',case,word,a0,MOM[-1],flush=True)
# Multiply the effective diamond bracket −3/2+3π²/28 times the
# remaining core's normalized raw expectation t²−1/3.
A,B=(MOM[1][i]-MOM[0][i]/3 for i in range(2))
C=(A*R(-3,2),B*R(-3,2)+A*R(3,28),B*R(3,28))
print('FINAL_SELECTED_RAW',case,word,C,'float',sum(float(x)*np.pi**(2*j) for j,x in enumerate(C)),flush=True)

EX_M0={(5,'0012'):(R(-8,3),R(347,1260)),(5,'0016'):(R(8,3),R(-347,1260)),(5,'0026'):(R(0),R(0)),(5,'0126'):(R(0),R(0)),(13,'0016'):(R(-4,45),R(0))}
EX_M2={(5,'0012'):(R(-1646,567),R(2239,7560)),(5,'0016'):(R(1052,945),R(-319,2835)),(5,'0026'):(R(-20,27),R(863,11340)),(5,'0126'):(R(-1012,2835),R(209,5670)),(13,'0016'):(R(296,1701),R(-23,1260))}
expected={(5,'0012'):(R(571,378),R(-11057,42336),R(103,9408)),(5,'0016'):(R(-53,315),R(2917,105840),R(-47,42336)),(5,'0026'):(R(5,9),R(-209,2160),R(863,211680)),(5,'0126'):(R(506,945),R(-55,588),R(209,52920)),(13,'0016'):(R(-433,2835),R(7811,317520),R(-23,23520))}
assert MOM==[EX_M0[(case,word)],EX_M2[(case,word)]]
AFF=tuple(v/(2 if word.count('0')==2 else 1) for v in C)
assert AFF==expected[(case,word)]
print('EXACT_SELECTED_AFFINE',case,word,AFF,flush=True)
