
import sys
import numpy as np
from scipy.special import roots_legendre,zeta
from math import pi
def grid(edges,n):
    x,w=roots_legendre(n)
    return (np.concatenate([a+(x+1)*(b-a)/2 for a,b in zip(edges,edges[1:])]),
            np.concatenate([w*(b-a)/2 for a,b in zip(edges,edges[1:])]))

from scipy.special import spence

from scipy.special import spence
def moments(n,trunc):
  R,Wr=grid([-trunc,-6,-3,-1,-.3,-.08,0,.08,.3,1,3,6,trunc],n)
  T,Wt=grid([0,.01,.06,.25,.8,1.6,pi],n)
  rr=R[:,None]; tt=T[None,:]
  z=np.exp(rr+1j*tt)
  D=spence(1-z).imag+rr*np.angle(1-z)
  ww=Wr[:,None]*Wt[None,:]
  si=np.sin(tt)
  A=np.exp(2*rr)
  B=(np.exp(rr)-1)**2+4*np.exp(rr)*np.sin(tt/2)**2
  X=2*rr
  Y=np.log(B)
  raw6=256/pi*ww*D**6/si**4
  raw4=64/pi*ww*D**4/si**2
  M0=np.sum(raw6/A)
  M1=np.sum(raw6)
  M2=np.sum(raw6*A)
  SX=np.sum(raw4*X*X)
  SY=np.sum(raw4*Y*Y)
  SXY=np.sum(raw4*X*Y)
  ba2=np.sum(-1024/pi*ww*D**6/si**2)
  bi2=np.sum(raw4*(X*X+Y*Y-X*Y))
  print(n,trunc,"M0,M1,M2",M0,M1,M2,"B20",ba2,"via banana",3*(M0-2*M1),"error",ba2-3*(M0-2*M1))
  print(n,trunc,"SXX,SYY,SXY",SX,SY,SXY,"B11",bi2,"via banana",1.5*SX,"error",bi2-1.5*SX)
for n,d in ((20,16),(40,22),(70,28)):
  moments(n,d)
