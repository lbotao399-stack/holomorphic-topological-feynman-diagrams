import numpy as np
from scipy.stats import qmc
from scipy.integrate import dblquad
from math import pi,log,sqrt,atan2
def parts(s,x):
 a=sqrt(s*(1-s)); b=s*x; dp=x+b;dm=x-b;L=1.5-s
 i1=x*log(x)-dp*log(a*a+dp*dp)/4-dm*log(a*a+dm*dm)/4-a/2*(atan2(dp,a)+atan2(dm,a))
 i2=log((a*a+dp*dp)/(a*a+dm*dm))/4
 return -8*x*(1-x*x)*L*i1,2*(1-x*x)**2*L*L*i2
J=sum(dblquad(lambda s,x:parts(s,x)[j],0,1,lambda x:0,lambda x:1,epsabs=1e-9,epsrel=1e-9)[0] for j in range(2))
gamma=.5772156649015329
B=16/15*(log(2)+gamma-1)-196/225
print("J double-quadrature",J,"B",B,"full tame coefficient",pi*pi*(-10/9+2*(J+B)/3))
def cold(t,seed=268):
 x,s,z=qmc.Sobol(3,scramble=True,seed=seed).random_base2(19).T
 r=z/(1-z)
 y=r*x; h=r*r*(1-x*x); ell=1.5-s
 d0=t-y; d1=t+y
 D0=d0*d0+h; D1=d1*d1+h
 den=(D0*D1)**1.5
 D0=np.sqrt(D0); D1=np.sqrt(D1)
 a=np.sqrt(s*(1-s))
 f0=np.exp(-a*D0); f1=np.exp(-a*D1)
 m0=(1-s)*t+s*y
 m1=(1-s)*t-s*y
 Ad=d0/D0*(f0*np.cos(m0)-1)-d1/D1*(f1*np.cos(m1)-1)
 Bj=(f0*np.sin(m0)/D0-f1*np.sin(m1)/D1)/2
 integrand=2*np.sin(y)*2*r*r*(h*ell*Ad+h*h*ell*ell*Bj/2)/den
 return np.mean(integrand/(1-z)**2)
for t in [0,.04,.02,.01,.005]:
 print('raw radial cubature after common scaling t=',t,cold(t),cold(t,112))
assert abs(cold(0)-J)<.01 

