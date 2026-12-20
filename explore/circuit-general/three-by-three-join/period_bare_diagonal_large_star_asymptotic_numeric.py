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
for N in [4,10,20,50,100,200,400]:
 print(N,np.sum(weight*(D/Dm)**N)*N/(4*np.pi),4*Dm/(3*np.sqrt(3)))
