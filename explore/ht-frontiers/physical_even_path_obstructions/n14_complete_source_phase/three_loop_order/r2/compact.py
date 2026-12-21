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
 def tube(self,gl,gu):
  yl,yu=1/gu,1/gl
  if sg(self.point(F(0),yu))!=1:return
  l,u=F(0),F(50)
  assert sg(self.point(u,yu))==-1 and sg(self.point(u,yl))==-1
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
A,B=Model(1,sys.argv[1]),Model(2,sys.argv[2])
if __name__=='__main__':
 import hashlib
 print('hashes',[hashlib.sha256(Path(p).read_bytes()).hexdigest() for p in sys.argv[1:]])
 lo,hi=F(1,5),F(2,5)
 for g in [lo,hi]:
  a,b=A.tube(g,g),B.tube(g,g)
  assert (a[0]>b[1] if g==lo else b[0]>a[1])
  print('rational witness',g,[[str(x) for x in t] for t in (a,b)])
 bounds=[]
 for j in range(20):
  l=lo+(hi-lo)*j/20;u=lo+(hi-lo)*(j+1)/20
  xa,xb=A.tube(l,u),B.tube(l,u);y=(1/u,1/l)
  def ratio(m,x):
   D=m.deriv((1,0),x,y); assert sg(D)==-1
   l,u=div(m.deriv((0,1),x,y),D)
   a,b=l,u
   for _ in range(10):
    t=(a+b)/2
    if sg(m.deriv((0,1),x,y,t))==-1:a=t
    else:b=t
   l=a;a,b=l,u
   for _ in range(10):
    t=(a+b)/2
    if sg(m.deriv((0,1),x,y,t))==1:b=t
    else:a=t
   return l,b
  da,db=[ratio(m,x) for m,x in ((A,xa),(B,xb))]
  z=add([(F(1),F(1)),scl(db,2),scl(da,-1)])
  bounds.append(z[0])
 print('minimum centered scaled derivative gap',float(min(bounds)), [round(float(v),3) for v in bounds])
 assert min(bounds)>F(88567,100000)
