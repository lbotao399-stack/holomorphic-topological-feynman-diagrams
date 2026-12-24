#!/usr/bin/env python3
"""Direct square quadrature of four universal diagonal moment formulas."""
from math import pi
import numpy as np
from scipy.special import roots_legendre,spence

def grid(edges,n):
    x,w=roots_legendre(n)
    return (np.concatenate([a+(x+1)*(b-a)/2 for a,b in zip(edges,edges[1:])]),
            np.concatenate([w*(b-a)/2 for a,b in zip(edges,edges[1:])]))

def btest(n):
    H,wt=grid([-170,-100,-64,-40,-25,-15,-8,-4,-2,0,2,4,8,15,25,40,64,100,170],n)
    l=-np.logaddexp(0,-H[None,:]); m=-np.logaddexp(0,-H[:,None]); t=np.exp(l);u=np.exp(m)
    L=-np.logaddexp(0,H[None,:]); M=-np.logaddexp(0,H[:,None])
    def dl(v,a,b):
        return np.where(a<=b,spence(1-v),pi*pi/6-a*b-spence(1-np.exp(b)))
    X=l-m;Y=L+M-m+1j*pi
    F=2*dl(t,l,L)+2*dl(u,m,M)-2*pi*pi/3+l*m+(l-m)*(L-M)-1j*pi*(l+m)
    W=wt[:,None]*wt[None,:]*np.exp(l+m+L+M)/np.expm1(l+m)**2/(2*pi)
    out=[np.sum(W*np.imag(F**4)),np.sum(W*np.imag(F**6)),np.sum(W*np.imag(F**6*(X*X-X*Y+Y*Y))),np.sum(W*np.imag(F**8))]
    return out
for n in (12,24,36,48,64):print(n,btest(n),flush=True)
