import sympy as S
from functools import lru_cache

r,u,L,T=S.symbols('r u L T')
a=r*r; g=1-a; f=(1+a)/g; d=2*r/g; z=1-u
c1=(1+z*r*d)/2;c2=r*(1+z*f)/2
I0=(1-r)*(1+a)/(2*(1+r)**3)
I1=-r*(1-r)/(1+r)**3
I3=-L/2
I2=I3-(1-r)*(a+4*r+1)/(2*(1+r)**3)
U=c1*c1*I0+2*c1*c2*I1+c2*c2*I2
V=-d*r*c1*I0-r*(f*c1+d*c2)*I1-f*r*c2*I2
W=d*d*I0+2*f*d*I1+f*f*I2
Z=I3-z*z*W
P=[0,S.Rational(5,8)*u*Z,(u-3*u*u)*U-2*u*u*z*V+S.Rational(3,4)*a*u*u*Z,S.Rational(4,7)*a*z*u*u*U]
@lru_cache(None)
def I(k,j):
 if j==0:return S.Rational(1,2*k+1)
 if k:return S.cancel((I(k-1,j)-I(k-1,j-1))/a)
 if j==1:return T/r
 return S.cancel(1/(2*(j-1)*g**(j-1))+S.Rational(2*j-3,2*(j-1))*I(0,j-1))
F=0
for j in (1,2,3):
 for (k,),c in S.Poly(S.expand(P[j]),u).terms():
  F+=S.cancel(4*g*c*I(k,j))
target=(-12*L*T/r**3
 +(S.Rational(-9,4)+2/(r+1)-2/(r-1)+12/r**2)*L
 +(-8/r+4/r**2+40/r**3-48/r**4+12/r**5)*T
 +4-12/(r+1)+12/r-44/r**2+48/r**3-12/r**4)
assert all(S.cancel(c)==0 for c in S.Poly(S.expand(7*F-target),L,T).coeffs())
lf,tf=S.log(r),S.atanh(r)
Q=-8*lf-4/r-17/r**2+16/r**3-3/r**4+8
boundary=(6*lf/r**2+Q)*tf
primitive=4*r+24/r-16/r**2+3/r**3-6*(lf+1)/r
assert S.simplify(target.subs({L:lf,T:tf})-S.diff(boundary+primitive,r)+S.Rational(9,4)*lf-6*lf/(1-r*r))==0
assert S.limit(boundary+primitive,r,0,dir='+')==S.Rational(4,3)
assert S.limit(boundary+primitive,r,1,dir='-')==9
print("exact rational coefficients, integral derivative identity and both endpoint limits verified")
