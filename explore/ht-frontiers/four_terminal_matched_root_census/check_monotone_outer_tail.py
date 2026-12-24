from fractions import Fraction as F
from math import comb
from functools import lru_cache
class I:
 def __init__(self,a,b=None): self.a,self.b=F(a),F(a if b is None else b)
 def __add__(s,t):
  if not isinstance(t,I):t=I(t)
  return I(s.a+t.a,s.b+t.b)
 __radd__=__add__
 def __neg__(s):return I(-s.b,-s.a)
 def __sub__(s,t):return s+-t
 def __rsub__(s,t):return -s+t
 def __mul__(s,t):
  if not isinstance(t,I):t=I(t)
  a=[s.a*t.a,s.a*t.b,s.b*t.a,s.b*t.b];return I(min(a),max(a))
 __rmul__=__mul__
 def __truediv__(s,t):
  if not isinstance(t,I):t=I(t)
  assert t.a>0
  return s*I(1/t.b,1/t.a)
mu=[F(comb(2*j,j)**2,16**j) for j in range(65)]
@lru_cache(None)
def m(q):
 D=N=0
 for j in range(64,-1,-1):
  D=q*D+mu[j]; N=q*N+mu[j]*F(2*j+1,2*j+2)
 T=mu[-1]*q**65/(1-q)
 lo,hi=N/(D+T),(N+T)/D
 return F((lo*2**32).__floor__(),2**32),F((hi*2**32).__ceil__(),2**32)
todo=[(F(0),F(2,3),F(0),F(1,2),0)]
N=dep=0
while todo:
 a,b,c,d,l=todo.pop()
 Z,K=I(a,b),I(c,d); Q=(1+Z)*K
 M=I(m(Q.a)[0],m(Q.b)[1]); cov=I(0,1/(8*(1-Q.b)))
 if Q.a>0:
  raw=(1-2*M+Q*M*M)/(2*Q*(1-Q))
  Mp=I(max(0,raw.a),min(cov.b,raw.b))
 else: Mp=cov
 Z2=Z*Z; Z3=Z2*Z; K2=K*K
 A=16*(Z-1)*K2+(24-12*Z-12*Z2)*K+7*Z2-7
 P=24*Z3+40*Z2-16*Z; R=-14*Z3-32*Z2-2*Z
 B=P*K2+R*K+7*Z2+6*Z-1
 C=A+B*M
 CK=4*(1-Z)*(6+3*Z-8*K)+(2*P*K+R)*M+B*(1+Z)*Mp
 CZ=16*K2-(12+24*Z)*K+14*Z+((72*Z2+80*Z-16)*K2+(-42*Z2-64*Z-2)*K+14*Z+6)*M+B*K*Mp
 hits=C.a<=0<=C.b
 if CK.a>0 and (not hits or CZ.b<0):
  assert CK.a>F(1887,10000)
  if hits: assert CZ.b<-F(2749,10**9)
  N+=1; dep=max(dep,l)
  continue
 assert l<24
 if l%2==0:
  e=(a+b)/2; todo.extend([(a,e,c,d,l+1),(e,b,c,d,l+1)])
 else:
  e=(c+d)/2; todo.extend([(a,b,c,e,l+1),(a,b,e,d,l+1)])
assert (N,dep)==(14466,23)
print('PASS',N,dep)
