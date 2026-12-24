import numpy as np
from numpy.polynomial.legendre import leggauss
import mpmath as mp
mp.mp.dps=28
mass=mp.gamma(mp.mpf(".5"))**3*mp.gamma(2)/mp.gamma(mp.mpf("3.5"))
assert abs(mass-8*mp.pi/15)<mp.mpf("1e-25")
def branch(t):
 if t<mp.mpf('.1'):
  return mp.sqrt(2)*sum((-t/2)**n/mp.factorial(n)*(mp.mpf(1)/(2*n+1)-mp.mpf(1)/(2*n+3)) for n in range(30))
 h=mp.sqrt(t/2)
 return mp.sqrt(mp.pi/t)*mp.erf(h)*(1-1/t)+mp.sqrt(2)*mp.exp(-t/2)/t

def direct(m,nu,n=16):
 x,w=leggauss(n); b=1/np.sqrt(2); x=b*(1+x)/2; w=b*w*(1-2*x*x)
 shape=(-1,)+(1,)*(m-1)
 rr=np.reshape(x*x,shape)
 ww=np.reshape(w,shape)
 return np.sum(np.prod(np.broadcast_arrays(*(np.moveaxis(ww,0,k) for k in range(m))),axis=0)/(1+sum(np.moveaxis(rr,0,k) for k in range(m)))**float(nu))
for m in range(1,6):
 nu=mp.mpf(m+(5 if m%2==0 else 4))/2
 equal=mp.quad(lambda t:t**(nu-1)*mp.exp(-t)*branch(t)**m,[0,.1,1,10,mp.inf])/mp.gamma(nu)
 val=direct(m,nu)
 print(m,mp.nstr(equal,20),format(val,'.16f'),mp.nstr(equal*mp.gamma(nu)/(mp.pi**(mp.mpf(m)/2)*mp.gamma(nu-mp.mpf(m)/2)),20))
 assert abs(float(equal)-val)<2e-13
