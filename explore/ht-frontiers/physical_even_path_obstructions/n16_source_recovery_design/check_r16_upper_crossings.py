from fractions import Fraction as F
from math import comb,factorial
from pathlib import Path
import json,sys
def add(X):
 X=list(X);return tuple(sum(x[j] for x in X) for j in (0,1))
def scl(X,c):return tuple(sorted(x*c for x in X))
def div(A,B):
 assert B[0]*B[1]>0
 q=[x/y for x in A for y in B];return min(q),max(q)
def sg(x):return 1 if x[0]>0 else -1 if x[1]<0 else 0
from functools import lru_cache
class Model:
 def __init__(self,r,file):
  self.r=r;self.C=[tuple(map(F,v)) for v in json.loads(Path(file).read_text())['coefficients']]
  if r==1:self.C=[scl(c,10**30) for c in self.C]
  E=10**15;self.C=[(F(a.numerator*E//a.denominator,E),-F(-b.numerator*E//b.denominator,E)) for a,b in self.C]
  M=[F(1)]+[F(0)]*7
  for _ in range(2*r):M=[sum(M[j]*F(comb(k,j),k-j+1) for j in range(k+1)) for k in range(8)]
  self.M=[v/r**k for k,v in enumerate(M)]
 def point(self,x,y):
  return add(scl(c,sum(comb(k,j)*(x/self.r)**j*y**(k-j)*self.M[k-j] for j in range(k+1))) for k,c in enumerate(self.C))
 @lru_cache(None)
 def tube(self,gl,gu):
  yl,yu=1/gu,1/gl
  if sg(self.point(F(0),yu))!=1:return
  l,u=F(0),F(50)
  assert sg(self.point(u,yu))==-1
  a,b=l,u
  for _ in range(20):
   t=(a+b)/2
   if sg(self.point(t,yu))==1:a=t
   else:b=t
  l=a;a,b=l,u
  for _ in range(20):
   t=(a+b)/2
   if sg(self.point(t,yl))==-1:b=t
   else:a=t
  return l,b
 from functools import lru_cache
 @lru_cache(None)
 def basis(self,x,y):
  xl,xu=x;yl,yu=y;n=6
  Z=(xl/self.r+yl,xu/self.r+yu)
  CM=[sum(comb(k,j)*(-1)**(k-j)*self.M[j] for j in range(k+1)) for k in range(8)]
  def wt(i,k,a,b):return sum(F(comb(k,h)*comb(i,h),comb(n,h))*a**(k-h)*(b-a)**h for h in range(min(i,k)+1))
  W=[[wt(i,k,*Z) for k in range(7)] for i in range(7)]
  T=[[wt(i,k,yl,yu) for k in range(7)] for i in range(7)]
  rows=[]
  for wz in W:
   for wy in T:
    def fac(j,a,b):
     return sum(comb(j,e)*e**a*(j-e)**b*CM[j-e]*wz[e-a]*wy[j-e-b] for e in range(a,j-b+1))
    rows.append([(fac(j,0,1),fac(j,1,0)) for j in range(1,8)])
  return rows
 def deriv(self,which,x,y,q=0):
  rows=[add(scl(self.C[j],a-q*b if which==(0,1) else b) for j,(a,b) in enumerate(row,1)) for row in self.basis(x,y)]
  return min(x[0] for x in rows),max(x[1] for x in rows)
if __name__=='__main__':
 from hashlib import sha256
 sys.set_int_max_str_digits(0)
 paths=sys.argv[1:]
 assert len(paths)==4
 hashes=[sha256(Path(p).read_bytes()).hexdigest() for p in paths]
 assert hashes==['e710272d20c65b1ec2ecf323fc2385e307897c01084adc8d346b8f4045ec83a0','9d9a36e992b58200cd7c3a1575bf21b8bd82be7ee757ab25f2a6e3ca13e54d20','1749e757e4373a6011adcf8a2c58c8b5231e399507d75d3d8de470a0bf8d3987','d859fadd369da2a97df9610816d338d546916eb4d20fc47130c2f3efb6036ca0']
 print('input hashes',hashes,flush=True)
 P=[Model(r,f) for r,f in enumerate(paths,1)]
 def ratios(m,x,y):
  D=m.deriv((1,0),x,y)
  if sg(D)!=-1:return None
  l,u=div(m.deriv((0,1),x,y),D)
  a,b=l,u
  for _ in range(10):
   t=(a+b)/2
   if sg(m.deriv((0,1),x,y,t))==-1:a=t
   else:b=t
  L=a;a,b=l,u
  for _ in range(10):
   t=(a+b)/2
   if sg(m.deriv((0,1),x,y,t))==1:b=t
   else:a=t
  return L,b
 def gap(a,b,l,u):
  x,y=a.tube(l,u),b.tube(l,u)
  if x is None or y is None:return None
  r,s=ratios(a,x,(1/u,1/l)),ratios(b,y,(1/u,1/l))
  if r is None or s is None:return None
  return b.r-a.r+b.r*s[0]-a.r*r[1]
 def order(a,b,g):
  x,y=a.tube(g,g),b.tube(g,g)
  assert x is not None and y is not None
  return 1 if y[0]>x[1] else -1 if x[0]>y[1] else 0
 lo,hi=F(1,5),F(2,5)
 for g in [lo,hi,F(1)]:
  ts=[a.tube(g,g) for a in P]
  print('raw point brackets',str(g),[list(map(float,t)) for t in ts],flush=True)
 for a in P[:3]:
  b=P[-1]
  assert order(a,b,lo)==-1 and order(a,b,hi)==1
  l,u=lo,hi
  for _ in range(12):
   m=(l+u)/2
   if order(a,b,m)==-1:l=m
   else:u=m
  L=l;l,u=lo,hi
  for _ in range(12):
   m=(l+u)/2
   if order(a,b,m)==1:u=m
   else:l=m
  assert order(a,b,L)==-1 and order(a,b,u)==1
  print('pair',a.r,b.r,'crossing bracket',str(L),str(u),float(L),float(u),flush=True)
  dist=[]
  def prove(l,u,n):
   t=gap(a,b,l,u)
   if t is not None and t>0:dist.append(t);return
   assert n,(a.r,l,u,t)
   m=(l+u)/2;prove(l,m,n-1);prove(m,u,n-1)
  for j in range(20):
   l=lo+(hi-lo)*j/20;v=lo+(hi-lo)*(j+1)/20
   prove(l,v,4)
  print('central slope passed',len(dist),float(min(dist)),flush=True)
 def top(m,g):
  l,u=F(0),F(50);y=1/g
  assert sg(m.point(u,y))==-1
  for _ in range(20):
   a=(l+u)/2
   if sg(m.point(a,y))==-1:u=a
   else:l=a
  return u
 b=P[-1]
 assert F(4,25)<1/F('6.0994148548')
 assert all(sg(a.point(F(0),F(25,4)))>0 for a in P[:3])
 for a in P[:3]:
  for j in range(40):
   l,u=F(4,25)+F(j,1000),F(4,25)+F(j+1,1000)
   assert a.tube(l,l)[0]>top(b,u),(a.r,'early',l,u)
  for j in range(320):
   l,u=F(2,5)+F(j,200),F(2,5)+F(j+1,200)
   assert b.tube(l,l)[0]>a.tube(u,u)[1],(a.r,'late',l,u)
  assert sg(a.point(F(1),F(0)))==1 and sg(a.point(F(27),F(0)))==-1 and sg(b.point(F(27),F(1,2)))==1
  print('outer order and pure-limit cutoff passed',a.r,flush=True)

