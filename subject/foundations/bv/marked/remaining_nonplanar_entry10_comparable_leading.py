import numpy as np
from fractions import Fraction as F
from numpy.polynomial.legendre import leggauss,legval
def grid(k,l):
 x,v=leggauss(k);phi=2*np.pi*np.arange(l)/l
 s=np.sqrt(1-x*x)
 return np.stack(((s[:,None]*np.cos(phi)).flatten(),(s[:,None]*np.sin(phi)).flatten(),np.repeat(x,l)),axis=1),np.repeat(v,l)/(2*l)
n,wn=grid(7,13);p,wp=grid(7,13)
z=lambda x:x[...,0]+1j*x[...,1]
L=lambda x:np.stack([x[...,2],-2*np.conj(z(x))],axis=-1)
D=lambda a,b:a[...,0]*b[...,1]-a[...,1]*b[...,0]
ZN=z(n); NT=n[:,2]; Ln=L(n); weight=wn[:,None]*wn[None,:]
def direct(h):
 k=legval(n@n.T,[h**i for i in range(9)])*weight
 acc=0j
 for q,w in zip(p,wp):
  lq=L(q);LB=np.array([lq[1],0]); Be=4*q[2]
  U=-(Be/4)*D(Ln,LB)
  bn=D(Ln,lq)
  V=-((ZN+z(q))*D(LB,Ln)+bn*D(np.array([0,-4]),Ln)+Be*D(lq,Ln))/4
  common=ZN[:,None]+h*ZN[None,:]
  nw=NT[:,None]-h*NT[None,:]
  H=z(q)*common*nw*(ZN[:,None]*U[:,None]*V[None,:]-h*ZN[None,:]*V[:,None]*U[None,:])
  acc+=w*np.sum(H*k)
 return acc/h**3
co={-2:F(64,675),-1:F(256,2625),0:F(128,7875),1:F(-256,23625),2:F(-64,2625)}
for h in [.125,.25,.5,.875,.99]:
 target=sum(float(c)*h**i for i,c in co.items())
 y=direct(h)
 print(h,y,target,abs(y-target))
 assert abs(y-target)<2e-13
