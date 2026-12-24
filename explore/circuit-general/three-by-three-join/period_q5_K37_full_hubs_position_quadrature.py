#!/usr/bin/env python3
"""Direct positive position-space quadrature of three q3 bare K3,6 periods."""
from math import pi
import numpy as np
from scipy.special import roots_legendre,spence

def grid(edges,n):
    x,w=roots_legendre(n)
    return (np.concatenate([a+(x+1)*(b-a)/2 for a,b in zip(edges,edges[1:])]),
            np.concatenate([w*(b-a)/2 for a,b in zip(edges,edges[1:])]))

from math import factorial
def evaluate(n,lim):
    rr,wr=grid([-lim,-7,-4,-2,-1,-.3,-.08,0,.08,.3,1,2,4,7,lim],n)
    tt,wt=grid([0,.01,.06,.25,.8,1.6,pi],n)
    R=rr[:,None]; T=tt[None,:];r=np.exp(R)
    A=r*r;B=(r-1)**2+4*r*np.sin(T/2)**2
    ss=4*r*r*np.sin(T)**2
    z,w=roots_legendre(max(32,n))
    z,w=(z+1)/2,w/2
    y=.5*z**4;wy=2*w*z**3
    U=np.concatenate([y,1-y]);V=np.concatenate([1-y,y]);WW=np.concatenate([wy,wy])
    u=np.zeros_like(B)
    for x,y,wgt in zip(U,V,WW):
        C=x+y*A;D=x*y*B;p=D/C
        k=1-p;kden=np.where(k<.02,1,k)
        J=np.where(k<.02,sum(6*factorial(j)/factorial(j+4)*k**j for j in range(9)),1/(3*kden)-p/(2*kden**2)+p*p/kden**3+p**3*np.log(p)/kden**4)
        u+=wgt*J/C
    area=wr[:,None]*wt[None,:]*ss**4/(20160*pi*B)
    return np.sum(area*u**7)
for n in (24,36,48,72,100):print(n,evaluate(n,16),flush=True)
