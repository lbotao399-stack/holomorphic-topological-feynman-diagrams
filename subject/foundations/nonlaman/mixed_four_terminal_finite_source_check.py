import numpy as np
from scipy.special import roots_jacobi, roots_legendre
x,wx=roots_jacobi(96,1,.5)
y,wy=roots_jacobi(96,-.5,.5)
x,y=(x[:,None]+1)/2,(y[None,:]+1)/2
p,q,s=x,(1-x)*y,(1-x)*(1-y)
M=p+2*q+3*s
B=p+4*q+9*s
V=B-M*M
W=(wx[:,None]*wy[None,:])/2**3.5
v,wv=roots_legendre(12); v=(v+1)/2;wv/=2
def G(u):
 f=np.ones_like(u); g=np.zeros_like(u)
 for source,term in [(1/3,3),(-1/2,0),(2/5,0)]:
  E=np.exp(source*((1-v)*u[:,:,None]+v*term))
  J=E@wv; Jd=E@(source*(1-v)*wv)
  f,g=f*J,g*J+f*Jd
 return f,g
def F(h):
 L=h-M*M; L0=h-B; u=M*L0/L; F,Fd=G(u)
 return np.sum(W*F*L0**1.5/L**2.5), np.sum(W*F*np.sqrt(L0/L)/V),np.sum(W*(F+2*u*Fd)/(2*np.sqrt(L0)*L**1.5))
C,T,Td=F(16)
print(C,T,Td)
assert abs(Td-(F(16.0001)[1]-F(15.9999)[1])/.0002)<3e-12
assert abs(Td-.004425267203969559)<1e-15
