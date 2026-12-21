#!/usr/bin/env python3
"""Direct positive large-q test for one identical-heavy graph (not a mixture)."""
import numpy as np
from math import pi,sqrt,exp
from scipy.special import roots_legendre,roots_laguerre
def grid(edges,n):
 xi,wi=roots_legendre(n)
 return (np.concatenate([a+(xi+1)*(b-a)/2 for a,b in zip(edges,edges[1:])]),
         np.concatenate([wi*(b-a)/2 for a,b in zip(edges,edges[1:])]))
def scaled(q,n=32):
 aa,ww=grid([0,.01,.1,.25,.40,.48,.5,.52,.60,.75,.9,.99,1],n)
 bb,wt=grid([-14,-8,-4,-2,-1,-.3,-.08,0,.08,.3,1,2,4,8,14],n)
 x=.5+np.tan(pi*(aa[:,None]-.5)); y=.5*np.exp(bb[None,:])
 jac=pi/np.cos(pi*(aa-.5))**2*ww
 A=x*x+y*y; B=(x-1)**2+y*y
 D=np.zeros_like(A)
 v,w=roots_legendre(24); v=(v+1)/2;w=w/2
 u,p=roots_laguerre(18)
 for j,t in zip(v,w):
  C=A*j+B*(1-j);a=j*(1-j)
  for U,P in zip(u,p):
   z=np.exp(-U/(q-1))
   D+=t*P*y/(z*C+(1-z)*a)
 # y^-1 dy = db. Multiply by N to get the saddle prefactor.
 return (2*q-1)*np.sum(jac[:,None]*wt[None,:]*D**(2*q-1))/pi
for q in [4,8,16,32,64,128,256]:
 print(q,scaled(q),sqrt(3)*exp(4/3),flush=True)
