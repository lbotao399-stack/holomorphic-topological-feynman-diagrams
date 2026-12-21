from fractions import Fraction as F
from math import factorial
import json,sys
def atan_interval(d,m):
 a=sum(F((-1)**k,(2*k+1)*d**(2*k+1)) for k in range(m))
 b=a+F((-1)**m,(2*m+1)*d**(2*m+1))
 return min(a,b),max(a,b)
def bound(coeff,m):
 q=tuple(map(F,coeff))
 assert len(q)==4
 A,B=atan_interval(5,m)
 C,D=atan_interval(239,max(2,m//3))
 pi_lower=16*A-4*D;pi_upper=16*B-4*C
 low=high=F(0)
 for k,(x,N) in enumerate(zip(q,(1,6,90,945))):
  u=x*pi_lower**(3+2*k)/N
  v=x*pi_upper**(3+2*k)/N
  low+=min(u,v);high+=max(u,v)
 return low,high
def bracket(coeff,digits=16):
 x=tuple(map(F,coeff))
 if not any(x):return F(0),F(0)
 D=10**digits
 m=16
 while True:
  a,b=bound(x,m)
  aa=a*D;bb=b*D
  lo=aa.numerator//aa.denominator
  hi=-((-bb.numerator)//bb.denominator)
  if hi-lo<=2:return F(lo,D),F(hi,D)
  m*=2
if __name__=='__main__':
 # JSON strings for the coefficients of pi^3*(1,zeta2,zeta4,zeta6).
 supplied=json.loads(sys.argv[1]) if len(sys.argv)>1 else ["-353207/102060","2047/1008","0","0"]
 print('certified bracket',bracket(supplied))
