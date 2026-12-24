#!/usr/bin/env python3
"""Direct positive position-space quadrature of three q3 bare K3,6 periods."""
from math import pi
import numpy as np
from scipy.special import roots_legendre,spence

def grid(edges,n):
    x,w=roots_legendre(n)
    return (np.concatenate([a+(x+1)*(b-a)/2 for a,b in zip(edges,edges[1:])]),
            np.concatenate([w*(b-a)/2 for a,b in zip(edges,edges[1:])]))
def evaluate(n,lim):
    rr,wr=grid([-lim,-4,-2,-1,-.3,-.08,0,.08,.3,1,2,4,lim],n)
    tt,wt=grid([0,.01,.06,.25,.8,1.6,pi],n)
    R=rr[:,None]
    T=tt[None,:]
    r=np.exp(R)

    A=r*r
    B=(r-1)**2+4*r*np.sin(T/2)**2
    s2=-4*r*r*np.sin(T)**2
    z,w=roots_legendre(max(32,n))
    z,w=(z+1)/2,w/2
    y=.5*z**4
    wy=2*w*z**3
    U=np.concatenate([y,1-y]);V=np.concatenate([1-y,y]);WW=np.concatenate([wy,wy])
    u=np.zeros_like(B);v=np.zeros_like(B)
    for x,y,wgt in zip(U,V,WW):
        C=x+y*A
        D=x*y*B
        X=(C-D)/D
        small=np.abs(X)<1e-3
        lc=np.log(C)-np.log(D)
        inv=1/np.where(small,1,X)**2/D
        j1=np.where(small,(.5-X/3+X**2/4-X**3/5+X**4/6)/D,(X-lc)*inv)
        j01=np.where(small,(.5-X/6+X**2/12-X**3/20+X**4/30)/D,((C/D)*lc-X)*inv)
        u+=wgt*j1
        v+=wgt*x*j01
    # Outer d^6z/pi^3 projected to plane: (1/12)*s^4; both half-planes.
    # Scalar-position Gamma normalization = 1/Gamma(3) = 1/2.
    area=wr[:,None]*wt[None,:]*r*r*s2*s2/(12*pi)
    return [np.sum(area*u**a*v**(6-a)) for a in (6,5,4)]
for n in (18,30,48,72):
    print(n,evaluate(n,13),flush=True)
