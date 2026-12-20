import numpy as np
from fractions import Fraction as F
from numpy.polynomial.legendre import leggauss,legval
def grid(k,l):
 x,v=leggauss(k);phi=2*np.pi*np.arange(l)/l
 s=np.sqrt(1-x*x)
 return np.stack(((s[:,None]*np.cos(phi)).flatten(),(s[:,None]*np.sin(phi)).flatten(),np.repeat(x,l)),axis=1),np.repeat(v,l)/(2*l)
n,wn=grid(8,17);p,wp=grid(8,17)
z=lambda x:x[...,0]+1j*x[...,1]
L=lambda x:np.stack([x[...,2],-2*np.conj(z(x))],axis=-1)
D=lambda a,b:a[...,0]*b[...,1]-a[...,1]*b[...,0]
ZN=z(n);NT=n[:,2]; l=L(n); weight=wn[:,None]*wn[None,:]
def direct(h):
 k=legval(n@n.T,[h**i for i in range(11)])*weight
 a=b=0j
 for p0,w in zip(p,wp):
  q=L(p0);LB=np.array([q[1],0]);Le=np.array([0,-4]);Be=4*p0[2];k0=D(l,q);PZ=z(p0)
  s=(-LB+l*k0[:,None])/2
  v=s*((ZN+PZ)/2)[:,None]+(-l*k0[:,None]*PZ-Le*k0[:,None]-Be*(q-l))/4
  U=D(v,s);V=D(v,l);V1=PZ*D(s,q)
  ns=NT[:,None]-h*NT[None,:]
  Z=ZN[:,None]+h*ZN[None,:]
  H=PZ*Z*ns*(ZN[:,None]*U[:,None]*V[None,:]-h*h*ZN[None,:]*V[:,None]*U[None,:])
  K=2*h*PZ**3*ns*(U[:,None]*V1[None,:]-V1[:,None]*U[None,:])
  a+=w*np.sum(H*k);b+=w*np.sum(K*k)
 return a,b
ca={1:F(-64,1575),2:F(128,3375),4:F(1024,165375),5:F(-64,11025),6:F(-11392,1488375)}
cb={1:F(-4096,14175),2:F(-16384,70875),3:F(32768,496125),4:F(65536,3472875),5:F(4096,385875)}
for h in [.125,.25,.5,.875,.99]:
 t=[sum(float(c)*h**i for i,c in zz.items()) for zz in (ca,cb)]
 yy=direct(h)
 print(h,yy,t,[abs(x-y) for x,y in zip(yy,t)])
 assert all(abs(x-y)<2e-13 for x,y in zip(yy,t))

