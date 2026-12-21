#!/usr/bin/env python3
"""Pure positive checks for the actual equal-heavy-count large-q family."""
import numpy as np
from math import pi,sqrt,exp,gamma
from scipy.special import roots_legendre,roots_laguerre
def grid(edges,n):
 x,w=roots_legendre(n)
 return (np.concatenate([a+(x+1)*(b-a)/2 for a,b in zip(edges,edges[1:])]),
         np.concatenate([w*(b-a)/2 for a,b in zip(edges,edges[1:])]))
def scaled(q,a=0,b=0,c=1,n=30):
 δ=a+b+c; N=2*q-δ; assert N%3==0
 aa,wa=grid([0,.02,.1,.25,.4,.47,.5,.53,.6,.75,.9,.98,1],n)
 bb,wb=grid([-12,-6,-3,-1,-.3,-.08,0,.08,.3,1,3,6,12],n)
 x=.5+np.tan(pi*(aa[:,None]-.5)); y=sqrt(3)/2*np.exp(bb[None,:])
 J=pi*wa/np.cos(pi*(aa-.5))**2
 A=x*x+y*y;B=(x-1)**2+y*y
 D0=np.zeros_like(A);D1=np.zeros_like(A);DZ=np.zeros_like(A)
 v,w=roots_legendre(18);v=(v+1)/2;w=w/2
 U,P=roots_laguerre(13); t=np.exp(-U/(q-1))
 for u,W in zip(v,w):
  C0=u+A*(1-u);C1=u+B*(1-u);CZ=A*u+B*(1-u)
  u0=u*(1-u);a0=u0*B;a1=u0*A
  for t0,W0 in zip(t,P):
   D0+=W*W0*y/(t0*C0+(1-t0)*a0)
   D1+=W*W0*y/(t0*C1+(1-t0)*a1)
   DZ+=W*W0*y/(t0*CZ+(1-t0)*u0)
 K=2**(δ-1)*np.prod([gamma(k) for k in (a,b,c) if k])
 return N*K*np.sum(J[:,None]*wb[None,:]*((2/sqrt(3))**3*D0*D1*DZ)**(N//3)*y**(δ-1)/(A**a*B**b))/pi
for q in [32,65,128,257]:
 print(q,scaled(q),8*sqrt(3)*exp(5/3)/5,flush=True)
