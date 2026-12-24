from fractions import Fraction as F
from math import isqrt
B=2**220
def I(a):
 a=F(a)*B;return a.__floor__(),a.__ceil__()
def add(x,y):return x[0]+y[0],x[1]+y[1]
def sub(x,y):return x[0]-y[1],x[1]-y[0]
def mul(x,y):
 z=[a*b for a in x for b in y];return min(z)//B,-(-max(z)//B)
def sq(x):
 assert x[0]>=0;return mul(x,x)
def sqrt(x):
 assert x[0]>=0;a=isqrt(x[0]*B);b=isqrt(x[1]*B);return a,b+(b*b!=x[1]*B)
def divr(x,q):
 a,b=F(x[0])/q,F(x[1])/q;return a.__floor__(),b.__ceil__()
def mean(q):
 a,b,T=I(1),sqrt(I(1-q)),I(q)
 for j in range(1,17):
  c=divr(sub(a,b),2)
  if c[1]<8: c=(0,max(c[1],0)); break
  c=(max(0,c[0]),max(0,c[1]))
  T=add(T,mul(I(2**j),sq(c)))
  a,b=divr(add(a,b),2),sqrt(mul(a,b))
 else:
  j+=1;c=divr(sub(a,b),2);c=(max(c[0],0),max(c[1],0))
 return divr((T[0],T[1]+mul(I(2**(j+1)),sq(c))[1]),2*q)
def residual(d,eta):
 q=(2-d)*(1-eta*d)/2
 A=-4*d*eta**2+6*d*eta-10*eta+1
 L=-6*d**3*eta**2+28*d**2*eta**2+5*d**2*eta-34*d*eta**2-19*d*eta+d+12*eta**2+14*eta-2
 return add(I(A),mul(I(L),mean(q)))
for eps in (F(1,60),F(1,100)):
 eta=F(1,6)+eps;l,h=F(1,10**12),F(1,1000)
 assert residual(l,eta)[0]>0 and residual(h,eta)[1]<0
 for j in range(90):
  m=(l+h)/2;lo,hi=residual(m,eta)
  assert lo>0 or hi<0
  if lo>0:l=m
  else:h=m
 import decimal
 decimal.getcontext().prec=80
 def dec(x):return decimal.Decimal(x.numerator)/decimal.Decimal(x.denominator)
 print('epsilon',eps,'delta_c bracket',dec(l),dec(h))
 lo=F(10**38*l).__floor__();hi=F(10**38*h).__ceil__()
 print('portable endpoints in 1e-38',lo,hi)
 assert residual(F(lo,10**38),eta)[0]>0 and residual(F(hi,10**38),eta)[1]<0
 print('PASS')
