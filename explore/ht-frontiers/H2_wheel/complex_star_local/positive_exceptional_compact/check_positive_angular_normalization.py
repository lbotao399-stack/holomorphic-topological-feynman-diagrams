import sympy as S
from fractions import Fraction as F
from math import comb
from functools import lru_cache
@lru_cache(None)
def ipow(j):
 if j==1:return (),F(1)
 if j<=0:return tuple((F(comb(-j,h),2*h+1),-h,0) for h in range(-j+1)),F(0)
 a,b=ipow(j-1);r=j-1
 return ((F(1,2*r),r,-r),*((F(2*j-3,2*j-2)*x,i,m) for x,i,m in a)),F(2*j-3,2*j-2)*b
@lru_cache(None)
def ch(k,l,A,B):
 T=A+B+A*B;BB=1+B;CC=1+A
 al=F(3,2)+k;be=1/al
 for h in range(1,6-k):be*=h/(al+h)
 M,N=k+1,l+1
 a=b=F()
 for h in range(7-N):
  z0=2*be*comb(6-N,h)*(-1)**h
  for j in range(N+h+1):
   u,v=ipow(7-M-j);c=z0*comb(N+h,j)*(-1)**(N+h-j);q=k+l+h
   for x,i,m in u:a+=c*x*T**(q+i)*BB**(l-k+5+m)*CC**(5+m)
   if v:b+=c*v*T**q*BB**(l-k+5)*CC**5
 return a,b

h=S.symbols("h", positive=True)
a=S.I; T=h*h; b=(T-a)/(1+a)
P,Q=ch(0,0,a,b)
P,Q=[S.cancel(f,extension=S.I) for f in (P,Q)]
assert S.limit(P/h,h,0)==0 and Q.subs(h,0)==S.Rational(4,1287)
# Phi(h^2)=h*atan(1/h); actual Euler normalization divides by h(1+h^2)^(7/2).
lin=S.limit((P+Q*h*S.atan(1/h))/(h*(1+h*h)**S.Rational(7,2)),h,0,dir="+")
euler=S.simplify(S.gamma(S.Rational(3,2))**2*S.gamma(S.Rational(9,2))/S.gamma(S.Rational(15,2)))
assert lin==euler==2*S.pi/1287
I=S.I
for theta,pole,reg in [(S.pi/4,13808*S.pi*S.exp(3*I*S.pi/8)/567567,(-72+290*I)*S.pi**2/80640),(3*S.pi/4,-13808*I*S.pi*S.exp(I*S.pi/8)/567567,(290+72*I)*S.pi**2/80640)]:
    lead=-6904*(1+I)*S.pi*S.exp(-5*I*theta/2)*(1-S.exp(2*I*theta))/567567
    regular=-S.pi**2*(109+181*I)*(S.exp(-2*I*theta)-1)/80640
    assert S.simplify(S.expand_complex(lead-pole))==0
    assert S.simplify(S.expand_complex(regular-reg))==0
print("PASS: physical J00 Euler/rational normalization agreement and both positive fixed-phase tangent benchmark factors")
