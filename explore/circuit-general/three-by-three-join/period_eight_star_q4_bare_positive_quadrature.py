#!/usr/bin/env python3
"""Direct positive position-space quadrature of the bare q4 eight-star graph samples."""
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
    a=np.zeros_like(B);b=np.zeros_like(B)
    for x,y,wgt in zip(U,V,WW):
        C=x*A+y*B;D=x*y;p=D/C
        k=1-p;kden=np.where(abs(k)<.15,1,k)
        v=np.minimum(np.maximum(k,-.15),.15)
        # The endpoint v=1 comes from the two nonmoving legs.
        J1=np.where(abs(k)<.15,sum(v**j/(j+2) for j in range(25)),(-np.log(p)-kden)/kden**2)
        J2=np.where(abs(k)<.15,sum(v**j/(j+3) for j in range(25)),(-np.log(p)-kden-kden**2/2)/kden**3)
        a+=wgt*x*y*J2/C
        b+=wgt*x*(J1-J2)/C
    area=2*wr[:,None]*wt[None,:]*ss**3*A/(factorial(6)*pi)
    return tuple(np.sum(area*a**(8-j)*b**j) for j in range(3))
for n in (24,36,48,72,100):print(n,evaluate(n,16),flush=True)

