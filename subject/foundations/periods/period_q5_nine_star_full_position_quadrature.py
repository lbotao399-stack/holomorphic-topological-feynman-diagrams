#!/usr/bin/env python3
"""Direct positive position-space quadrature of the strict q5 nine-star fixed-unit-edge graph."""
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
        C=x*A+y*B;D=x*y;p=D/C
        k=1-p;kden=np.where(abs(k)<.15,1,k)
        J=np.where(abs(k)<.15,sum(6*factorial(j)/factorial(j+4)*np.minimum(np.maximum(k,-.15),.15)**j for j in range(20)),1/(3*kden)-p/(2*kden**2)+p*p/kden**3+p**3*np.log(p)/kden**4)
        u+=wgt*J/C
    area=wr[:,None]*wt[None,:]*2*r*r*ss**4/(factorial(8)*pi)
    return np.sum(area*u**9)
for n,lim in ((24,14),(36,16),(48,18),(72,20),(100,22)):
 v=evaluate(n,lim)
 print(n,lim,v,flush=True)
