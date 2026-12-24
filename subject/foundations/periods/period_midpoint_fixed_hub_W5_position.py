#!/usr/bin/env python3
"""Independent positive four-external-marker-type fixed-midpoint graph check."""
import numpy as np
from math import pi
from scipy.special import roots_legendre,spence
def grid(edges,n):
 x,w=roots_legendre(n)
 return np.concatenate([a+(x+1)*(b-a)/2 for a,b in zip(edges,edges[1:])]),np.concatenate([w*(b-a)/2 for a,b in zip(edges,edges[1:])])
def check(n,L):
 l,wl=grid([-L,-9,-5,-2,-.8,-.3,-.07,0,.07,.3,.8,2,5,9,L],n)
 t,wt=grid([0,.0001,.001,.01,.05,.2,.5,1,2,pi-.5,pi-.05,pi-.005,pi],n)
 w=np.exp(l[:,None]+1j*t[None,:])
 z=(1+w)/2
 D=np.imag(spence(1-z))+np.angle(1-z)*np.log(abs(z))
 return float(16*np.sum(wl[:,None]*wt[None,:]*D**2)/pi)
for n,L in [(20,15),(32,18),(48,20),(64,21)]:print(n,L,check(n,L),flush=True)
