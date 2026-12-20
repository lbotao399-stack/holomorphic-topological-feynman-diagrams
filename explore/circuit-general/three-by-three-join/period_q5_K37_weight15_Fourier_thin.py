#!/usr/bin/env python3
"""Same-pole ordinary Fourier sum and exact weight-15 quotient replay."""
import bz2, re, hashlib, subprocess
import period_external_hoffman_rank_replay as Q
import period_external_hoffman_indecomposable_replay as R
from fractions import Fraction as F
def add_table(T,f,size,sha):
 a=subprocess.check_output(['curl','-fsSL','--retry','2','--max-time','40','-r',f'0-{size-1}',Q.U+f])
 assert len(a)==size and hashlib.sha256(a).hexdigest()==sha
 for m in re.finditer(rb'Fill mzv(\d+)\(([^)]*)\)\s*=([^;]*);',bz2.decompress(a)):
  T[tuple(map(int,m[2].split(b',')))]=Q.parse(m[3].translate(None,b' \n\t\r'+bytes((92,))))
T=Q.load()
add_table(T,'mzv14.prc.bz2',171323,'20ccb929dd9f93953153f9da8af8a0c490d1877bc6ce641e6ba2a55393c1b6fd')
add_table(T,'mzv15.prc.bz2',534198,'737ab40563ec6bcb0e64d7918de69588408c51428600d49a6a0677a355a8c747')
n=15
H=[Q.coords(Q.z(*a),T) for a in Q.hoffman(n)]
D=[Q.coords(Q.P(a,b),T) for j in range(2,n//2+1) for a in Q.hoffman(j) for b in Q.hoffman(n-j)]
S=Q.coords(Q.z(15),T)
print('preliminary ranks',R.rank(H),R.rank(D),R.rank(D+[S]),R.rank(H+D+[S]),flush=True)
assert len(H)==R.rank(H)==R.rank(H+D+[S])==28
assert R.rank(D)==24 and R.rank(D+[S])==25
from fractions import Fraction as F
from collections import Counter
from functools import lru_cache
from math import comb,factorial
@lru_cache(None)
def sh(a,b):
 if not a or not b:return {a+b:1}
 out=Counter()
 for t,c in sh(a[1:],b).items():out[(a[0],)+t]+=c
 for t,c in sh(a,b[1:]).items():out[(b[0],)+t]+=c
 return dict(out)
@lru_cache(None)
def prodw(n1,n2):
 if n1==n2==0:return {():1}
 p=(1,) if n1 else (0,1)
 out=Counter()
 for w,c in (prodw(n1-1,n2) if n1 else prodw(0,n2-1)).items():
  for t,e in sh(p,w).items():out[t]+=c*e
 return dict(out)
def idxs(w):
 last=-1
 out=[]
 for i,x in enumerate(w):
  if x:out.append(i-last);last=i
 assert last==len(w)-1
 return tuple(out)
@lru_cache(None)
def pidx(n1,n2):
 return {idxs(w):c for w,c in prodw(n1,n2).items()} if n1+n2 else {}
@lru_cache(None)
def st(a,b):
 if not a or not b:return {a+b:1}
 out=Counter()
 for t,c in st(a[1:],b).items():out[(a[0],)+t]+=c
 for t,c in st(a,b[1:]).items():out[(b[0],)+t]+=c
 for t,c in st(a[1:],b[1:]).items():out[(a[0]+b[0],)+t]+=c
 return dict(out)
def vector():
 vec=Counter()
 for np in range(7):
  nm=6-np
  a=F((-1)**nm*comb(6,np)*2,45)
  for k in (1,2):
   for hp in range(k+1):
    hm=k-hp
    for lp in range(np+1):
     for lm in range(nm+1):
      j=lp+lm+(k==1)
      c=a*comb(k,hp)*(2 if k==1 else -1)*comb(np,lp)*comb(nm,lm)*F(factorial(j),2**(j+1))
      for u,d in pidx(lp+hp,np-lp).items():
       for v,e in pidx(lm+hm,nm-lm).items():
        for t,f in st(u[1:],v[1:]).items():vec[(u[0]+v[0]+j+1,)+t]+=c*d*e*f
 out={k:v for k,v in vec.items() if v}
 assert all(sum(k)==15 and k[0]>=3 for k in out)
 return out
V=vector()
import hashlib,json
print('Fourier vector',len(V),hashlib.sha256(json.dumps([(k,str(v)) for k,v in sorted(V.items())],separators=(',',':')).encode()).hexdigest(),flush=True)

E=Q.coords(Q.linear(*[(v,Q.z(*k)) for k,v in V.items()]),T)
print('E Fourier',E,flush=True)
print('ranks with E',R.rank(D+[S,E]),R.rank(H+D+[S,E]),flush=True)

assert len(V)==742
assert hashlib.sha256(json.dumps([(k,str(v)) for k,v in sorted(V.items())],separators=(',',':')).encode()).hexdigest()=='40ad768e4fe8373f706f15a0c0ea33f25c9b073dd459a81a338e881b2e0b0baf'
assert E=={(b'z2^6', b'z3'): F(-46463104, 1576575), (b'z2^5', b'z5'): F(92140288, 444675), (b'z2^4', b'z7'): F(-1203376, 28875), (b'z2^3', b'z3^3'): F(-384, 77), (b'z2^3', b'z9'): F(-1032376, 525), (b'z2^2', b'z3^2', b'z5'): F(368, 11), (b'z2^2', b'z3', b'z5z3'): F(256, 11), (b'z11', b'z2^2'): F(264082, 33), (b'z2^2', b'z5z3z3'): F(-640, 11), (b'z2', b'z3^2', b'z7'): F(4160, 11), (b'z2', b'z3', b'z5^2'): F(1280, 11), (b'z2', b'z3', b'z7z3'): F(960, 11), (b'z2', b'z5', b'z5z3'): F(-1680, 11), (b'z13', b'z2'): F(9534731, 330), (b'z2', b'z7z3z3'): F(-320, 11), (b'z2', b'z5z5z3'): F(448, 11), (b'z3^5',): F(32, 33), (b'z3^2', b'z9'): F(-67750, 99), (b'z3', b'z5', b'z7'): F(11840, 33), (b'z3', b'z9z3'): F(-4640, 99), (b'z3', b'z6z4z1z1'): F(-160, 11), (b'z5^3',): F(-68167, 105), (b'z5', b'z7z3'): F(8, 1155), (b'z5z3', b'z7'): F(1622, 5), (b'z15',): F(-58924193549, 950400), (b'z9z3z3',): F(1832, 99), (b'z7z3z5',): F(3571, 165), (b'z6z4z3z1z1',): F(-160, 11)}
assert R.rank(D+[S,E])==26 and R.rank(H+D+[S,E])==28
a,b,c=(b'z9z3z3',),(b'z7z3z5',),(b'z6z4z3z1z1',)
assert all(x not in z for x in (a,b,c) for z in D+[S])
