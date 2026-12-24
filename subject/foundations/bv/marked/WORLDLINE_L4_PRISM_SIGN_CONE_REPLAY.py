import sympy as s
from sympy.polys.matrices import DomainMatrix
z=s.symbols('Z1:6');u=s.symbols('U1:6')
edges=[tuple(map(int,e)) for e in '03 02 34 01 12 14 35 25 45'.split()]
B=s.zeros(9,5)
for k,(i,j) in enumerate(edges):
 if i:B[k,i-1]=-1
 if j:B[k,j-1]=1
M=(-s.diag(*(B*s.Matrix(u)))*B).row_join(s.diag(*(B*s.Matrix(z)))*B[:,:4])
m=DomainMatrix.from_Matrix(M)
D=m.det().as_expr()
F=s.factor(D/u[-1])

import numpy as np
from itertools import permutations
F=s.Poly(s.expand(F),*u,*z)
rows=[]; src1=(2,2,1,3); src2=(2,2,1,2)
for mon,c in F.terms():
 us=[i for i,e in enumerate(mon[:5]) for _ in range(e)]
 zs=[i for i,e in enumerate(mon[5:]) for _ in range(e)]
 rows.append((c,us,zs))
from itertools import combinations_with_replacement
Z=(0,*z)
PG=[]
for p in permutations(range(6)):
 es=[tuple(sorted((p[i],p[j]))) for i,j in edges]
 if set(es)!=set(edges):continue
 idx=[edges.index(k) for k in es]; sig=(-1)**sum(x>y for j,x in enumerate(idx) for y in idx[j+1:])
 PG.append((p,sig))
assert len(PG)==12

test0=(5*z[0]**3*z[2]+z[0]**3*z[4]-8*z[0]**2*z[2]**2+4*z[0]*z[2]**3)
f=s.expand(sum(sg*test0.xreplace(dict(zip(z,[Z[qq[i]]-Z[qq[0]] for i in range(1,6)]))) for qq,sg in PG))
from collections import defaultdict
from itertools import combinations_with_replacement,permutations
CC=list(combinations_with_replacement(range(5),2)); lookup={k:i for i,k in enumerate(CC)}
def cc(a,b):return lookup[tuple(sorted((a,b)))]
def wick(f):
 Ws=defaultdict(int)
 for k,us,zs in rows:
  a,b,c,d=us; U=[(cc(a,b),cc(c,d)),(cc(a,c),cc(b,d)),(cc(a,d),cc(b,c))]
  for fm, fc in s.Poly(f,*z).terms():
   fs=[i for i,m in enumerate(fm) for _ in range(m)]
   for p in permutations(range(4)):
    V=tuple(cc(a,fs[b]) for a,b in zip(zs,p))
    for u0 in U:Ws[tuple(sorted(u0+V))]+=int(k*fc)
 Ws={t:v for t,v in Ws.items() if v}

 return Ws
Ws=wick(f)
print(len(Ws),sum(map(abs,Ws.values())),flush=True)

import ctypes as C, ctypes.util, math, time, functools
from itertools import combinations
g=C.CDLL(ctypes.util.find_library('gmp'))
class Zint(C.Structure):
 _fields_=[('alloc',C.c_int),('size',C.c_int),('ptr',C.c_void_p)]
for name,args in {'init':[C.POINTER(Zint)],'clear':[C.POINTER(Zint)],'set_si':[C.POINTER(Zint),C.c_long],'add':[C.POINTER(Zint)]*3,'sub':[C.POINTER(Zint)]*3,'mul':[C.POINTER(Zint)]*3,'mul_2exp':[C.POINTER(Zint),C.POINTER(Zint),C.c_ulong],'divexact':[C.POINTER(Zint)]*3,'cmp':[C.POINTER(Zint)]*2,'sizeinbase':[C.POINTER(Zint),C.c_int],'export':[C.c_void_p,C.POINTER(C.c_size_t),C.c_int,C.c_size_t,C.c_int,C.c_size_t,C.POINTER(Zint)]}.items():
 binding=getattr(g,'__gmpz_'+name);binding.argtypes=args
 if name=='cmp':binding.restype=C.c_int
 elif name=='sizeinbase':binding.restype=C.c_size_t
 elif name=='export':binding.restype=C.c_void_p
 else:binding.restype=None
 globals()['g_'+name]=binding
class Big:
 def __init__(self,k=0):
  self.z=Zint();g_init(self.z)
  if k:g_set_si(self.z,k)
 def __del__(self):g_clear(self.z)
 def __add__(self,o):p=Big();g_add(p.z,self.z,o.z);return p
 def __mul__(self,o):p=Big();g_mul(p.z,self.z,o.z);return p
 def __lshift__(self,k):p=Big();g_mul_2exp(p.z,self.z,k);return p
 def __truediv__(self,o):p=Big();g_divexact(p.z,self.z,o.z);return p
one=Big(1); bitwidth=176
dp=[0]+[4**i*bitwidth for i in range(8)]
entries=[Big() for _ in CC]; det=Big()
for m in (4,5):
 for ss in combinations(range(9),m):
  clusters=list(range(6))
  for j in ss:
   u,v=edges[j]; k,l=clusters[u],clusters[v]
   if k==l:break
   clusters=[k if y==l else y for y in clusters]
  else:
   pp=one<<sum(dp[j] for j in ss)
   if m==5:det=det+pp
   else:
    for t,(i,j) in enumerate(CC):
     if clusters[i+1]!=clusters[0] and clusters[j+1]!=clusters[0]:
      entries[t]=entries[t]+pp
# Recursive multivariate Horner, factoring most frequent variable first.
vcnt=0
@functools.lru_cache(None)
def pair(k):
 return entries[k[0]]*entries[k[1]]
def ev(words):
 global vcnt
 if words and all(len(k)==2 for k in words):
  out=Big()
  for k,v in words.items():out=out+Big(v)*pair(k)
  return out
 unit=words.get((),0); freq=[0]*15
 for k in words:
  for i in set(k):freq[i]+=1
 if not any(freq):return Big(unit)
 v=max(range(15),key=lambda j:freq[j])
 Y={};N={}
 for k,j in words.items():
  if v in k:
   q=k.index(v);Y[k[:q]+k[q+1:]]=j
  else:N[k]=j
 R=ev(Y)*entries[v]
 if N:R=R+ev(N)
 vcnt+=1
 if vcnt%1000==0:print('node',vcnt,flush=True)
 return R
def quotient(Ws):
 start=time.monotonic()
 N=ev(Ws)
 print('nodes',vcnt,'seconds',time.monotonic()-start,'bits',g_sizeinbase(N.z,2),flush=True)
 D=det*det
 if N.z.size<0:print('negative integer leading')
 else: print('positive integer leading')
 Q=N/D
 reconstruct=Q*D
 assert g_cmp(reconstruct.z,N.z)==0
 L=(g_sizeinbase(Q.z,2)+7)//8
 buf=(C.c_ubyte*L)();count=C.c_size_t()
 g_export(buf,C.byref(count),-1,1,0,0,Q.z)
 v=np.frombuffer(buf,dtype=np.uint8)
 tmp=np.zeros((L//22+1)*22,dtype=np.uint8);tmp[:L]=v
 v=memoryview(tmp).cast('B')
 B=1<<bitwidth; carry=0;p=z=n=0;lo=0;hi=0; norm=0; coeff={}
 for k,j0 in enumerate(range(0,len(v),22)):
  q=int.from_bytes(v[j0:j0+22],'little')+carry
  if q>=B//2:q-=B;carry=1
  else:carry=0
  q*=1 if Q.z.size>0 else -1
  norm+=abs(q)
  if q>0:p+=1
  elif q<0:n+=1;lo=min(q,lo)
  else:z+=1
  hi=max(q,hi)
  if q:
   ds=[];ii=k
   for _ in range(8):ds.append(ii%4);ii//=4
   assert max(ds)<=3 and 0<=14-sum(ds)<=3,(k,ds,q)
   coeff[(14-sum(ds),*ds)]=q
 assert 4*sum(map(abs,Ws.values()))*55**6*149**14 < B//2
 print('coefficient summary',p,z,n,lo,hi,'l1',norm,flush=True)
 return coeff

h0=z[2]**2*z[1]*(z[3]-z[2])
h=s.expand(sum(sg*h0.xreplace(dict(zip(z,[Z[qq[i]]-Z[qq[0]] for i in range(1,6)]))) for qq,sg in PG))
assert h!=0 and h.subs({z[0]:0,z[1]:0})==0 and h.subs({z[3]:z[2],z[4]:z[2]})==0
assert f.subs({z[0]:0,z[1]:0})==0 and f.subs({z[3]:z[2],z[4]:z[2]})==0
assert s.Matrix([[s.Poly(p,*z).coeff_monomial(m) for m in set(s.Poly(f,*z).monoms()+s.Poly(h,*z).monoms())] for p in [f,h]]).rank()==2
Fcoef=quotient(Ws)
Hcoef=quotient(wick(h))
missing={a:k for a,k in Hcoef.items() if a not in Fcoef}
print('outside Q_f support',len(missing),sum(k<0 for k in missing.values()),sum(k>0 for k in missing.values()),flush=True)
print('H covering negative Q_f',[(a,Hcoef.get(a,0)) for a,k in Fcoef.items() if k<0],flush=True)

from fractions import Fraction as R
for sg in [-1,1]:
 tight=min((R(Fcoef[a],-sg*h),a,Fcoef[a],h) for a,h in Hcoef.items() if sg*h<0)
 print('coefficient radius',sg,tight,flush=True)

for X,Y in [(1,1),(3,-11)]:
 mix={a:X*k+Y*Hcoef.get(a,0) for a,k in Fcoef.items()}
 bad={a:c for a,c in mix.items() if c<0}; rem={a:c for a,c in mix.items() if c>0}
 assert len(bad)==6 and set(bad.values())=={-24*X}
 for a,c in bad.items():
  for b,v in rem.items():
   d=tuple(2*x-y for x,y in zip(a,b))
   if b<d and min(v,rem.get(d,0))>=-c//2:
    rem[b]+=c//2;rem[d]+=c//2
    break
  else:raise AssertionError((X,Y,a))
 assert sum(rem.values())>0
 print('strict certified endpoint',R(Y,X), 'positive remainder',sum(rem.values()),flush=True)
