from scipy.integrate import dblquad
from math import *
for k in [1.,2.,4.,16.,64.,256.]:
 def f(s,x):
  a=k*sqrt(s*(1-s)); b=k*s*x;dp=x+b;dm=x-b;ell=1.5-s
  i1=x*log(x)-dp*log(a*a+dp*dp)/4-dm*log(a*a+dm*dm)/4-a/2*(atan2(dp,a)+atan2(dm,a))
  i2=log((a*a+dp*dp)/(a*a+dm*dm))/4
  return 2*(-4*x*(1-x*x)*ell*i1+k*(1-x*x)**2*ell*ell*i2)
 J=dblquad(f,0,1,lambda _:0,lambda _:1,epsabs=2e-8,epsrel=2e-8)[0]
 print(k,J,J-16*log(k)/15)

