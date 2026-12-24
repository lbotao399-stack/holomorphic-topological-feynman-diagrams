from fractions import Fraction as F
from functools import lru_cache
from math import comb
import sys
slabs=[
 ['.60 .625 -5.914902 -5.761208 .7593958 .7685526 .1441414',
  '.625 .65 -6.0217764 -5.8563247 .7662526 .7756941 .1430977'],
 ['.65 .675 -6.1376653 -5.9585293 .7733941 .7831642 .141908',
  '.675 .70 -6.2641934 -6.0689501 .7808642 .7910162 .140556'],
 ['.70 .725 -6.403453 -6.15 .7887162 .7993155 .1390211',
  '.725 .75 -6.5582043 -6.24 .7970155 .8081442 .1372773'],
 ['.75 .775 -6.7321959 -6.37 .8058442 .817607 .1352905',
  '.775 .80 -6.9307028 -6.53 .815307 .8278407 .1330151']]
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
 def __truediv__(s,t):
  if not isinstance(t,I): t=I(t)
  assert t.a>0
  return s*I(1/t.b,1/t.a)
mu=[F(comb(2*j,j)**2,16**j) for j in range(131)]
@lru_cache(None)
def m(q):
 D=N=0
 for j in range(130,-1,-1):
  D=q*D+mu[j];N=q*N+mu[j]*F(2*j+1,2*j+2)
 T=mu[-1]*q**131/(1-q)
 return N/(D+T),(N+T)/D
def full(z,k):
 Z=I(*z);K=I(*k);Q=(1+Z)*K;M=I(m(Q.a)[0],m(Q.b)[1])
 Z2=Z*Z;Z3=Z2*Z;K2=K*K
 A=16*(Z-1)*K2+(24-12*Z-12*Z2)*K+7*Z2-7
 B=(24*Z3+40*Z2-16*Z)*K2+(-14*Z3-32*Z2-2*Z)*K+7*Z2+6*Z-1
 P=24*Z3+40*Z2-16*Z; R=-14*Z3-32*Z2-2*Z
 Mq=(1-2*M+Q*M*M)/(2*Q*(1-Q))
 Cz=16*K2-(12+24*Z)*K+14*Z+((72*Z2+80*Z-16)*K2+(-42*Z2-64*Z-2)*K+14*Z+6)*M+B*K*Mq
 Ck=4*(1-Z)*(6+3*Z-8*K)+(2*P*K+R)*M+B*(1+Z)*Mq
 return A+B*M,Cz,Ck
def C(z,k):
 _,Cz,Ck=full(z,k)
 zm,km=sum(z)/2,sum(k)/2
 return full((zm,zm),(km,km))[0]+Cz*I(z[0]-zm,z[1]-zm)+Ck*I(k[0]-km,k[1]-km)
out=[]
for row in sum(slabs,[]):
 t0,t1,_,_,za,zb,_=map(F,row.split());ka,kb=t0/(1+t0),t1/(1+t1)
 queue=[((za,zb),(ka,kb),0)]
 N=dep=0;cap=F(-100)
 while queue:
  a,b,d=queue.pop();E=C(a,b)
  if E.b<-F(1,1000):
   N+=1;dep=max(dep,d);cap=max(cap,E.b);continue
  assert E.a<-F(1,1000) and d<18,(a,b,d,float(E.a),float(E.b))
  if d%2==0:
   mid=sum(a)/2;queue+= [((a[0],mid),b,d+1),((mid,a[1]),b,d+1)]
  else:
   mid=sum(b)/2;queue+= [(a,(b[0],mid),d+1),(a,(mid,b[1]),d+1)]
 print(t0,t1,N,dep,(cap*10**9).__ceil__())
 out.append(cap)
assert max(out)<-F(1,1000)
print('PASS C<-1/1000 throughout every terminal continuation box')
