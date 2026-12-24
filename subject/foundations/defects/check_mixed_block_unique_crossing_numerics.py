import numpy as np
from scipy.special import gamma, gammaincinv, sici
from scipy.stats import qmc
from itertools import product
from math import pi
def U(x):return (np.cos(x)+np.sin(x)/x+x*(sici(x)[0]-pi/2))/2
def raw(k,seed,m=20):
    # Original quotient conductance/heat quadrature, no Laplace h and no half-square.
    zz=qmc.Sobol(8,scramble=True,seed=seed).random_base2(m)
    shapes=[1.5,1.5,.5,.5,.5]
    w=gammaincinv(shapes,zz[:,:5]); theta=w/w.sum(axis=1)[:,None]
    S=gammaincinv(2.5,zz[:,5])
    phi=pi*(zz[:,6]-.5); u=np.tan(phi); ju=pi/np.cos(phi)**2
    v=zz[:,7]; ell=v-.5; other=ell**2+1/6
    F=np.sin(pi*u/2); G=np.cos(4*pi*u)
    tot=np.zeros_like(u)
    for i,j,l in product([-1,1],repeat=3):
        d0=1-u; d1=1+u; d2=1-i*u;d3=1-j*u;d4=1-l*u
        eta=sum(theta[:,col]*d*d for col,d in enumerate([d0,d1,d2,d3,d4]))
        r=S/eta
        phase=k*((1-v)+v*l*u)
        z=np.exp(-k*k*v*(1-v)/(4*r*theta[:,4]))
        tot+= l*d2*d3*eta**(-2.5)*z*(ell*d4*np.cos(phase)-other*k*np.sin(phase)/(2*r))
    return 2/np.sqrt(pi)*gamma(2.5)*np.prod(gamma(shapes))/gamma(sum(shapes))*np.mean(tot*F*G*ju)
def reduced(k,seed,m=20):
    z=qmc.Sobol(3,scramble=True,seed=seed).random_base2(m)
    x,y=(2*z[:,:2]-1).T; sg=np.where(x+y<0,-1,1);x*=sg;y*=sg; v=z[:,2]
    a=x/np.sqrt(1-x*x);b=y/np.sqrt(1-y*y)
    rh=2/(a+b); h=rh*rh;u=(b-a)/(a+b)
    ell=v-.5; other=ell**2+1/6
    T=np.zeros_like(u); B=np.zeros_like(u)
    for tau in [-1,1]:
      d=1-tau*u; D=np.sqrt(d*d+h); phase=k*(1-v+tau*v*u)
      damping=np.exp(-abs(k)*np.sqrt(v*(1-v))*D)
      T+=tau*d/D*np.cos(phase)*damping
      B+=tau*k/(2*D)*np.sin(phase)*damping
    return pi*pi*np.mean(np.sin(pi*u/2)*np.cos(4*pi*u)*(x+y)**2*(ell*T-h*other*B/2))

from scipy.optimize import brentq
def full(k,seed):return pi*pi*(-4*np.cos(k)/9+2*U(k)/3)+reduced(k,seed,m=19)
for seed in [212,402]:
  for R in [7*pi/3,5*pi/2-9/20,5*pi/2+9/20,8*pi/3]:
    print(seed,R,full(R,seed))
  print('diagnostic bracket root',seed,brentq(lambda R:full(R,seed),7*pi/3,8*pi/3,xtol=1e-7))

