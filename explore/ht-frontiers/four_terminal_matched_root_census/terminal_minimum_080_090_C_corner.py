from fractions import Fraction as F
from functools import lru_cache
from math import comb
import sys
slabs=[
 ['.8 .8125 -7.0385448 -6.8182788 .8260407 .8328016 .1292238 .1330727',
  '.8125 .825 -7.157552 -6.921295 .8315016 .8385288 .1277237 .1317563'],
 ['.825 .8375 -7.2873842 -7.0323707 .8372288 .8445563 .1260942 .1303379',
  '.8375 .85 -7.4301478 -7.1528304 .8432563 .850925 .1243155 .1288043'],
 ['.85 .8625 -7.5886231 -7.28435 .849625 .857684 .1223616 .1271393',
  '.8625 .875 -7.7665808 -7.42909 .856384 .8648937 .1201986 .1253224'],
 ['.875 .8875 -7.969304 -7.5898978 .8635937 .8726288 .1177807 .1233275',
  '.8875 .9 -8.2044916 -7.7706213 .8713288 .8809834 .1150437 .1211204']]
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
t,z=F('.8875'),F('.8809834'); k=t/(1+t)
c=full((z,z),(k,k))[0]
print('C corner x1e9', (c.a*10**9).__floor__(),(c.b*10**9).__ceil__())
assert c.a>F('.001')
print('PASS exact positive C corner in highest terminal rectangle')
