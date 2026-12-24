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
    rr,wr=grid([-lim,-8,-4,-2,-1,-.3,-.08,0],n)
    tt,wt=grid([0,.01,.06,.25,.8,1.6,pi],n)
    R=rr[:,None]; T=tt[None,:];r=np.exp(R)
    z=r*np.exp(1j*T)
    D=spence(1-z).imag+R*np.angle(1-z)
    X=2*R
    Y=np.log((r-1)**2+4*r*np.sin(T/2)**2)
    return -4096/5760*(2/pi)*np.sum(wr[:,None]*wt[None,:]*D**6*2*Y*(X-Y))
for n in (24,48,72,100):print(n,evaluate(n,26),flush=True)
