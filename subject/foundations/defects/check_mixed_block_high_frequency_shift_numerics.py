import numpy as np
from math import pi
from scipy.stats import qmc
for seed in [11,41,102]:
 zz=qmc.Sobol(2,scramble=True,seed=seed).random_base2(19)
 x,y=(2*zz-1).T
 s=np.where(x+y<0,-1.,1.); x*=s;y*=s
 a=x/np.sqrt(1-x*x); b=y/np.sqrt(1-y*y)
 u=(b-a)/(a+b)
 # inverse distance times h/D in the two reflected folds
 f=((1-x*x)**1.5-(1-y*y)**1.5)*(a+b)/2
 for P,Q in [(pi/2,4*pi),(1e-4,5e-5)]:
  CE=-5*pi*pi/24*np.mean((x+y)**2*np.sin(P*u)*np.cos(Q*u)*f)
  print(seed,'P,Q',P,Q,'coefficient',CE)

