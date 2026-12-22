from fractions import Fraction as F
from functools import lru_cache
from math import comb
import sys
slabs=[
 ['.11 .15 -4.711347 -4.571800 .649618 .661912 .144471',
  '.15 .2 -4.801985 -4.641347 .657912 .672236 .145872',
  '.2 .25 -4.897545 -4.731985 .668236 .682580 .147066',
  '.25 .3 -4.999023 -4.827545 .678580 .693015 .147889'],
 ['.3 .35 -5.107603 -4.929023 .689015 .703617 .148361',
  '.35 .4 -5.224736 -5.037603 .699617 .714468 .148492',
  '.4 .45 -5.352936 -5.154036 .710468 .725662 .148281'],
 ['.45 .5 -5.496694 -5.277980 .721662 .737309 .147717',
  '.5 .55 -5.657102 -5.413761 .733309 .749545 .146775',
  '.55 .6 -5.838695 -5.564148 .745545 .762546 .145417']]

class I:
 def __init__(self,a,b=None):self.a,self.b=F(a),F(a if b is None else b)
 def __add__(s,t):
  if not isinstance(t,I):t=I(t)
  return I(s.a+t.a,s.b+t.b)
 __radd__=__add__
 def __neg__(s):return I(-s.b,-s.a)
 def __sub__(s,t):return s+-t
 def __rsub__(s,t):return -s+t
 def __mul__(s,t):
  if not isinstance(t,I):t=I(t)
  u=[s.a*t.a,s.a*t.b,s.b*t.a,s.b*t.b];return I(min(u),max(u))
 __rmul__=__mul__
mu=[F(comb(2*j,j)**2,16**j) for j in range(85)]
@lru_cache(None)
def m(q):
 D=N=0
 for j in range(84,-1,-1):
  D=q*D+mu[j];N=q*N+mu[j]*F(2*j+1,2*j+2)
 T=mu[-1]*q**85/(1-q)
 return N/(D+T),(N+T)/D
def C(z,k):
 Z=I(*z);K=I(*k);Q=(1+Z)*K;M=I(m(Q.a)[0],m(Q.b)[1])
 Z2=Z*Z;Z3=Z2*Z;K2=K*K
 A=16*(Z-1)*K2+(24-12*Z-12*Z2)*K+7*Z2-7
 B=(24*Z3+40*Z2-16*Z)*K2+(-14*Z3-32*Z2-2*Z)*K+7*Z2+6*Z-1
 return A+B*M
out=[]
for row in sum(slabs,[]):
 t0,t1,_,_,za,zb,_=map(F,row.split());ka,kb=t0/(1+t0),t1/(1+t1)
 queue=[((za,zb),(ka,kb),0)]
 N=dep=0;cap=F(-100)
 while queue:
  a,b,d=queue.pop();E=C(a,b)
  if E.b<-F(1,50):
   N+=1;dep=max(dep,d);cap=max(cap,E.b);continue
  assert E.a<-F(1,50) and d<18,(a,b,d,float(E.a),float(E.b))
  if d%2==0:
   mid=sum(a)/2;queue+= [((a[0],mid),b,d+1),((mid,a[1]),b,d+1)]
  else:
   mid=sum(b)/2;queue+= [(a,(b[0],mid),d+1),(a,(mid,b[1]),d+1)]
 print(t0,t1,N,dep,(cap*10**9).__ceil__())
 out.append(cap)
assert max(out)<-F(1,50)
print('PASS C<-1/50 throughout every terminal continuation box')
