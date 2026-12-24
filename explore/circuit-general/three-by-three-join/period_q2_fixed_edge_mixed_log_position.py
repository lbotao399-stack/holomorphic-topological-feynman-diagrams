#!/usr/bin/env python3
"""Independent disk/inversion quadrature for the q2 log-decorated scalar."""
from math import pi
import numpy as np
from scipy.special import roots_legendre,spence
def grid(edges,n):
 x,w=roots_legendre(n)
 return (np.concatenate([a+(x+1)*(b-a)/2 for a,b in zip(edges,edges[1:])]),
         np.concatenate([w*(b-a)/2 for a,b in zip(edges,edges[1:])]))
def run(n):
 r,wr=grid([0,.00001,.0001,.001,.01,.1,.5,.9,.99,.999,.9999,1],n)
 t,wt=grid([0,.00001,.0001,.001,.01,.05,.2,.5,1,2,pi],n)
 z=r[:,None]*np.exp(1j*t[None,:])
 X=2*np.log(r[:,None]);Y=np.log(abs(1-z)**2)
 D=np.imag(spence(1-z))+np.angle(1-z)*np.log(abs(z))
 Q=X*Y-X*(Y-X)/r[:,None]**2
 return float(np.sum(wr[:,None]*wt[None,:]*(4*D)**3*Q/np.sin(t[None,:]))/(2*pi))
for n in [20,32,48,64]:
 v=run(n);print(n,v,flush=True)
assert abs(v-353.90736750018525)<2e-9
