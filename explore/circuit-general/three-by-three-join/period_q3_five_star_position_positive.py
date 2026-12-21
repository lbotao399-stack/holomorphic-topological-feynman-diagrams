#!/usr/bin/env python3
"""Numerical direct q3 five-star scalar via strictly positive simplex factors."""
from scipy.special import roots_legendre,spence
import numpy as np
from math import pi
def grid(edges,n):
 x,w=roots_legendre(n)
 return (np.concatenate([a+(x+1)*(b-a)/2 for a,b in zip(edges,edges[1:])]),np.concatenate([w*(b-a)/2 for a,b in zip(edges,edges[1:])]))

def starpos(A,B,ng):
 x,w=grid([0,.000001,.0001,.01,.2,.5,.8,.99,.9999,.999999,1],ng)
 ans=np.zeros_like(A)
 for u,W in zip(x,w):
  a=u*(1-u);v=(A*u+B*(1-u))/a-1
  with np.errstate(divide='ignore',invalid='ignore'):
    val=np.where(abs(v)<1e-4,(.5-v/3+v*v/4-v**3/5)/a,(v-np.log1p(v))/(a*v*v))
  ans+=W*val
 return ans
def diag(n):
 r,wr=grid([0,.001,.01,.1,.5,.9,.99,.999,.9999,1],n)
 E,T=grid([0,.0001,.001,.01,.1,.5,1.,2.,pi],n)
 z=r[:,None]*np.exp(1j*E[None,:]); jac=r[:,None]*wr[:,None]*T[None,:]
 A=abs(z)**2;B=abs(1-z)**2
 Sin=np.imag(z)**4
 S=starpos(A,B,n)
 V=np.sum(jac*Sin*S**5)
 R=starpos(1/A,B/A,n)
 U=np.sum(jac*Sin/A**6*R**5)
 print(n,4/(3*pi)*V,4/(3*pi)*U,4/(3*pi)*(U+V),flush=True)
for n in [12,20,36,48]:diag(n)
