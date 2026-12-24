"""Standalone integrity and convergence check for exact q19 nonpositive seeds."""
import hashlib
from itertools import combinations,permutations
from operator import itemgetter
from fractions import Fraction as F
from math import lcm
from pathlib import Path
from collections import Counter
import numpy as np

E=list(combinations(range(5),2))
N=19
P={e:i for i,e in enumerate(E)}
PER=tuple(itemgetter(*(P[tuple(sorted((p[i],p[j])))] for i,j in E)) for p in permutations(range(5)))
def profile(a):
 return tuple(sum(c for e,c in zip(E,a) if i in e)-N for i in range(5))
def cut_matrix():
 cuts=[];rnd=[]
 for mask in range(1,1023):
  forest=list(range(5))
  def root(i):
   while forest[i]!=i:i=forest[i]
   return i
  b=np.zeros(10,dtype=np.int16);rank=0
  for k,(i,j) in enumerate(E):
   if (mask>>k)&1:
    b[k]=2
    I,J=root(i),root(j)
    if I!=J:forest[I]=J;rank+=1
  cuts.append(b);rnd.append(N*(mask.bit_count()-rank))
 return np.array(cuts,dtype=np.int16).T,np.array(rnd,dtype=np.int16)
def validate(chunks):
 cuts,const=cut_matrix()
 out={};degrees=Counter();margin={};D0=D1=1
 for report,lines in chunks:
  sha,h,L,H=report
  assert hashlib.sha256(lines).hexdigest()==sha
  prev=""
  R=[];B=[]
  for line in lines.decode().splitlines():
   a,*z=line.split("\t");assert a>prev and len(a)==10 and a.isascii() and a.isdigit() and all(int(c)>0 for c in a)
   prev=a;assert a not in out
   v=tuple(map(int,a));assert sum(v)==57 and v==min(g(v) for g in PER)
   d=profile(v);assert min(d)<=0 and -max(x for x in d if x<=0)==h and min(d)>=-2
   C,D=map(F,z);assert f"{a}\t{C}\t{D}"==line
   # 31/10 < pi < 22/7 is often insufficient for these cancellation-prone
   # coefficients; recompute a tight exact Machin interval below.
   D0=lcm(D0,C.denominator);D1=lcm(D1,D.denominator)
   R.append(v);B.append((C,D))
   out[a]=line
  assert len(R)==H-L
  m=int(np.min(np.asarray(R,dtype=np.int16)@cuts-const))
  assert m>=1
  margin[h]=min(margin.get(h,m),m)
  def atan(k):
   z=sum((F((-1)**i,(2*i+1)*k**(2*i+1)) for i in range(24)),F(0))
   return z,z+F(1,49*k**49)
  a,b=atan(5);c,d=atan(239);P=(16*a-4*d,16*b-4*c)
  assert all(min(C+p*p*D for p in P)>0 for C,D in B)
  degrees[h]+=len(R)
 body=''.join(out[a]+'\n' for a in sorted(out)).encode()
 return degrees,margin,hashlib.sha256(body).hexdigest(),body,(D0,D1)

if __name__=="__main__":
 import argparse,json,sys,base64,zlib
 ps=argparse.ArgumentParser()
 ps.add_argument("manifest",help="JSON array of [digest, degree, lo, hi, file] or '-' for packed stdin.")
 ps.add_argument("--out")
 a=ps.parse_args()
 if a.manifest=="-":
  manifest=json.loads(sys.stdin.buffer.readline())
  S=[((sha,h,L,H),zlib.decompress(base64.b64decode(sys.stdin.buffer.read(k),validate=True))) for sha,h,L,H,k in manifest]
 else:
  S=[((sha,h,L,H),Path(p).read_bytes()) for sha,h,L,H,p in json.loads(Path(a.manifest).read_text())]
 degrees,M,pin,body,D=validate(S)
 assert degrees=={0:34353,1:8502,2:1131}
 print("SEED_BUNDLE",dict(degrees),"CUT_MARGIN",M,"SHA256",pin,len(body),flush=True)
 print("COMMON DENOMINATORS",*D,flush=True)
 if a.out:Path(a.out).write_bytes(body)
