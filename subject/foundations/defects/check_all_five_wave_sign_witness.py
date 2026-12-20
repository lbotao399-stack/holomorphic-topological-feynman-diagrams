import math as m
from scipy.integrate import quad
from scipy.special import sici
from itertools import product
def outer_raw(R,s,odd):
 h=(m.sin if odd else m.cos)((1-2*s)*R)
 # Raw return time Z=1/a², fixed residual 2; evaluate before radial reduction.
 J=quad(lambda a:4*m.exp(-4*a*a-R*R*s*(1-s)/(4*a*a))/m.sqrt(m.pi),0,m.inf,epsabs=1e-10)[0]
 return h*J
I=quad(lambda s:(s-.5)*outer_raw(m.pi,s,True),0,1,epsabs=1e-9)[0]
X0=quad(lambda s:outer_raw(m.pi,s,True),0,1,epsabs=1e-9)[0]
Y0=quad(lambda s:outer_raw(m.pi/4,s,False),0,1,epsabs=1e-9)[0]
Y1=quad(lambda s:s*outer_raw(m.pi/4,s,False),0,1,epsabs=1e-9)[0]
assert abs(X0)<1e-12 and abs(Y1-Y0/2)<1e-9
factor=I*Y0+X0*(Y0/2+Y1)
assert abs(factor-I*Y0)<1e-12
for Rz,sg in [(2*m.pi/3,1),(m.pi/6,-1)]:
 freqs=[m.pi/3,m.pi/2,m.pi,m.pi/4,Rz]
 assert len(set(freqs))==5 and min(freqs)>0
 K=m.pi*m.pi/3*m.cos(freqs[0])*m.sin(freqs[1])*m.cos(Rz)*factor
 assert sg*K>0
 if sg==1:assert K>=m.pi*m.pi*m.exp(-5*m.pi/4)/1536
 print('Rz/pi',Rz/m.pi,'raw profile and signed S4 period',K)
print('independent Gaussian return time, x odd split and both all-five signs passed')
