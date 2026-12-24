import numpy as np
from scipy.special import roots_legendre,spence
n=190
u,w=roots_legendre(n);u=(u+1)/2;w=w/2
a=np.pi*u[:,None];b=(np.pi-a)*u[None,:];c=np.pi-a-b
z=np.sin(b)/np.sin(c)*np.exp(1j*a)
D=np.imag(spence(1-z))+np.angle(1-z)*np.log(abs(z))
zz=np.exp(1j*np.pi/3)
Dm=np.imag(spence(1-zz))+np.angle(1-zz)*np.log(abs(zz))
weight=np.pi*(np.pi-a)*w[:,None]*w[None,:]/(np.sin(a)*np.sin(b)*np.sin(c))

tau=np.sqrt(3)*Dm
for name,fac,k,j in [('none',.5,8*Dm/(3*np.sqrt(3)),32/27),('two',2*np.sin(a)**2,8*Dm/np.sqrt(3),20/27),('three',4*np.sin(a)*np.sin(b)*np.sin(c),8*Dm,-4/27)]:
 for N in [100,200,400]:
  val=np.sum(weight*fac*(D/Dm)**N)*N/np.pi
  print(name,N,val,k,N*(val/k-1),j*tau-1)
