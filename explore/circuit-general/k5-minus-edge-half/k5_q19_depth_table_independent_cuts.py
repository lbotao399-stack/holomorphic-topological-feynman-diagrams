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
 import argparse
 p=argparse.ArgumentParser()
 p.add_argument("file");p.add_argument("--depth",type=int,required=True);p.add_argument("--count",type=int,required=True)
 a=p.parse_args()
 cuts,K=cut_matrix()
 M=1000;block=[];N0=0;last="";h=hashlib.sha256()
 def group(lo):
  R=np.asarray(lo,dtype=np.int16)
  return int((R@cuts-K).min())
 def atan(r):
  v=sum((F((-1)**j,(2*j+1)*r**(2*j+1)) for j in range(24)),F(0));return v,v+F(1,49*r**49)
 low,hi=atan(5);i,j=atan(239);p=(16*low-4*j,16*hi-4*i)
 with open(a.file,"rb") as f:
  for line in f:
   x,c,d=line.decode().split("\t");C,D=F(c),F(d);v=tuple(map(int,x))
   assert len(v)==10 and min(v)>0 and sum(v)==57
   assert v==min(g(v) for g in PER)
   assert x>last and min(profile(v))==-a.depth and min(C+z*z*D for z in p)>0
   assert line==f"{x}\t{C}\t{D}\n".encode()
   h.update(line);last=x;N0+=1;block.append(v)
   if len(block)==256:
    M=min(M,group(block));block=[]
 if block:M=min(M,group(block))
 assert M>=1 and N0==a.count
 print("DEPTH_TABLE_INDEPENDENT",a.depth,N0,M,h.hexdigest(),flush=True)
