from scipy.special import roots_legendre,spence
from scipy.optimize import root
import numpy as np
from math import pi
import mpmath as mp
def grid(edges,n):
 x,w=roots_legendre(n)
 return (np.concatenate([a+(x+1)*(b-a)/2 for a,b in zip(edges,edges[1:])]),np.concatenate([w*(b-a)/2 for a,b in zip(edges,edges[1:])]))


def starpos(A,B,ng):
 x,w=grid([0,.000001,.0001,.01,.2,.5,.8,.99,.9999,.999999,1],ng)
 out=[np.zeros_like(A) for _ in range(3)]
 for u,W in zip(x,w):
  a=u*(1-u);v=(A*u+B*(1-u))/a-1
  with np.errstate(divide='ignore',invalid='ignore'):
    val=np.where(abs(v)<1e-4,(.5-v/3+v*v/4-v**3/5)/a,(v-np.log1p(v))/(a*v*v))
    # (1-t)/(1+v t). The tail at very large v is evaluated using v^-1 not v^2.
    other=np.where(abs(v)<1e-4,(.5-v/6+v*v/12-v**3/20)/a,((1+1/v)*np.log1p(v)-1)/(a*v))
  out[2]+=W*val
  out[0]+=W*u*other
  out[1]+=W*(1-u)*other
 return out
def every(n):
 r,wr=grid([0,.001,.01,.1,.5,.9,.99,.999,.9999,1],n)
 E,T=grid([0,.0001,.001,.01,.1,.5,1.,2.,pi],n)
 z=r[:,None]*np.exp(1j*E[None,:]); jac=r[:,None]*wr[:,None]*T[None,:]
 A=abs(z)**2;B=abs(1-z)**2; W=jac*np.imag(z)**4 * 4/(3*pi)
 S=starpos(A,B,n);R=starpos(1/A,B/A,n)
 out={}
 for a in range(6):
  for b in range(a,6-a):
   c=5-a-b
   out[a,b,c]=float(np.sum(W*(S[0]**a*S[1]**b*S[2]**c+R[0]**a*R[1]**b*R[2]**c/A**6)))
 return out
if __name__=='__main__':
 for n in [20,36,48]:
  print(n,every(n),flush=True)
