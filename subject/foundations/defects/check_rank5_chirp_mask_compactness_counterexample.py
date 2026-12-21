import numpy as np
from scipy.special import roots_legendre
x,w=roots_legendre(640)
phi=np.exp(-1/(1-x*x))
density=np.exp(-x*x)-0.7*np.exp(-2*(x-0.5)**2)  # synthetic real signed law
limit=(w*density)@phi/4
assert abs(limit)>1e-3
for n in (400,900):
 a=np.sqrt(2*np.pi*n)
 H=phi*np.cos(2*a*x+x*x)
 b=(1+np.cos((a+x)**2))/2
 assert a+x.min()>0
 U=(w*density)@H
 M=(w*density)@(b*H)
 assert abs(U)<1e-5 and abs(M-limit)<1e-5
print('fixed-shape chirp width and synthetic signed direct calibration pass')
