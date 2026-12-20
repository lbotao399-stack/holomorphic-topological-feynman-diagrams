import numpy as np
from scipy.special import sici
from scipy.integrate import quad
from math import sin,cos,pi,sqrt,exp
def closed(R):
 return -(sin(R)+R*cos(R)+R*R*(sici(R)[0]-pi/2)+2*(sin(R)-R*cos(R))/R**2)/16
def split(R):
 return quad(lambda s:(s-.5)*exp(-2*R*sqrt(s*(1-s)))*sin((1-2*s)*R),0,1,epsabs=2e-11)[0]
def raw_return(R):
 # Z=1/a² maps the return F_Z(2) dZ to 4 exp(-4a²)da.
 return quad(lambda s:(s-.5)*sin((1-2*s)*R)*quad(
  lambda a:4*exp(-4*a*a-R*R*s*(1-s)/(4*a*a))/sqrt(pi),0,np.inf,epsabs=2e-10
 )[0],0,1,epsabs=2e-9)[0]
for R in [pi,.7,2*pi,3*pi,5*pi]:
 a,b,c=closed(R),split(R),raw_return(R)
 assert abs(a-b)<2e-9 and abs(b-c)<2e-8
 print('R/pi',R/pi,'Si',a,'split',b,'raw return heat-time',c)
for n in range(1,9):
 R=n*pi
 assert (-1)**n*closed(R)>0
 # first paired half-wave is strictly signed; all next pairs have same sign.
 first=quad(lambda x:sin(x)*((R+x)**-5-(R+pi+x)**-5),0,pi)[0]
 assert first>0
 assert (-1)**n*closed(R)>1.5*R*R*first
assert -split(pi)>=exp(-pi)/64
print('finite signs for all n by paired half-waves; first eight sampled')

