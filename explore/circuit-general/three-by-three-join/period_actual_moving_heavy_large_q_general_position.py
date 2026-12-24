#!/usr/bin/env python3
"""Direct positive large-q test for one identical-heavy graph (not a mixture)."""
import numpy as np
from math import pi,sqrt,exp,gamma
from scipy.special import roots_legendre,roots_laguerre
def grid(edges,n):
 xi,wi=roots_legendre(n)
 return (np.concatenate([a+(xi+1)*(b-a)/2 for a,b in zip(edges,edges[1:])]),
         np.concatenate([wi*(b-a)/2 for a,b in zip(edges,edges[1:])]))
def scaled(q,a=0,b=0,c=1,n=32):
 aa,ww=grid([0,.01,.1,.25,.40,.48,.5,.52,.60,.75,.9,.99,1],n)
 bb,wt=grid([-14,-8,-4,-2,-1,-.3,-.08,0,.08,.3,1,2,4,8,14],n)
 x=.5+np.tan(pi*(aa[:,None]-.5)); y=.5*np.exp(bb[None,:])
 jac=pi/np.cos(pi*(aa-.5))**2*ww
 A=x*x+y*y; B=(x-1)**2+y*y
 D=np.zeros_like(A)
 v,w=roots_legendre(24); v=(v+1)/2;w=w/2
 u,p=roots_laguerre(18)
 for j,t in zip(v,w):
  C=A*j+B*(1-j);av=j*(1-j)
  for U,P in zip(u,p):
   z=np.exp(-U/(q-1))
   D+=t*P*y/(z*C+(1-z)*av)
 # y^-1 dy = db. Multiply by N to get the saddle prefactor.
 delta=a+b+c;N=2*q-delta
 # Factor y^{delta-2} dy = y^{delta-1} db and the hub edge powers.
 pref=2**(delta-1)*np.prod([gamma(k) for k in (a,b,c) if k])
 return N*pref*np.sum(jac[:,None]*wt[None,:]*y**(delta-1)*D**N/(A**a*B**b))/pi

for a,b,c in [(0,0,0),(0,0,1),(1,0,0),(1,1,0),(3,1,2)]:
 d=a+b+c
 K=2**(a+b)*sqrt(3)*exp(4/3)*np.prod([gamma(k) for k in (a,b,c) if k])
 C=103/30-11*d/6+3*(a-b)**2/2+c*c/2-c/3
 for q in [64,128,256]:
  v=scaled(q,a,b,c)
  print((a,b,c),q,v,K,(2*q-d)*(v/K-1),C,flush=True)
