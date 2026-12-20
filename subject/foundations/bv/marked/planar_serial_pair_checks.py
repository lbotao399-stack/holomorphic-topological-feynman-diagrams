import sys
from fractions import Fraction as F
from math import comb, pi
from functools import lru_cache
import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.special import gamma
import sympy as sy
import odd_three_point as odd

# Normalized J_n=π^-1 int sin^(2n)(phi)/(A-B*cos(phi)) dphi:
# J_0=(A²-B²)^-1/2, and
# J_n = [binom(2n-2,n-1)/4^(n-1)] A/B² + (1-A²/B²) J_(n-1).
A,B=sy.symbols('A B',positive=True)
def J(n):
 if n==0:return 1/sy.sqrt(A*A-B*B)
 return sy.Rational(comb(2*n-2,n-1),4**(n-1))*A/B**2+(1-A*A/B**2)*J(n-1)
@lru_cache(None)
def Jc(n,c):
 return (-1)**(c-1)*sy.diff(J(n),A,c-1)/sy.factorial(c-1)
q=F(13,2);d=int(2*q);n=int(q-F(3,2))
xx,ww=leggauss(160);phi=np.pi*(xx+1)/2
for aa,bb in ((F(5,4),F(3,4)),(F(11,6),F(4,5)),(F(9,4),F(7,8))):
 for c in (1,2,3,6):
  r=Jc(n,c).subs({A:sy.Rational(aa),B:sy.Rational(bb)})
  num=0.5*np.dot(ww,(np.sin(phi)**(2*n))/(float(aa)-float(bb)*np.cos(phi))**c)
  assert abs(float(r)-num)<1e-11
  if aa==F(5,4):print('ANGLE_EXACT_DIV_PI',n,c,r,'err',abs(float(r)-num),flush=True)
# The generic azimuth radical really is a quartic, not a universal quadratic.
eta=sy.symbols('eta')
xi=sy.Rational(3,2);chi=sy.Rational(2);nu=sy.Rational(1,3)
disc=sy.expand((xi**2+eta**2+chi**2+nu**2-2-2*xi*eta*chi*nu)**2-4*(xi**2-1)*(1-eta**2)*(chi**2-1)*(1-nu**2))
assert sy.degree(disc)==4 and sy.gcd(disc,sy.diff(disc,eta))==1
print('SQUAREFREE_AZIMUTH_QUARTIC',disc,flush=True)
# Verify dimension-13 prolate measure by unweighted Gaussian integral.
# Foci at ±1/2; rho²+z²=(xi²+eta²−1)/4.
xx,ww=leggauss(140)
u=(xx+1)/2;wu=ww/2
xi=(1+u)/(1-u)
f=(1/(2**d))*(xi[:,None]**2-xx[None,:]**2)*(((xi[:,None]**2-1)*(1-xx[None,:]**2))**n)*np.exp(-(xi[:,None]**2+xx[None,:]**2-1)/4)
area=2*pi**((d-1)/2)/gamma((d-1)/2)
got=area*np.einsum('i,j,ij->',wu*2/(1-u)**2,ww,f)
assert abs(got/pi**(d/2)-1)<2e-12
print('PROLATE_MEASURE_GAUSSIAN',got/pi**(d/2),flush=True)
# Independent three-center star by Schwinger simplex.
pt=np.array([[0.,0.,0.],[0.,0.,1.],[.71,.0,.39]])
beta=(3,4,4)
D2=((pt[:,None]-pt[None,:])**2).sum(axis=-1)
dist=(np.sqrt(D2[1,2]),np.sqrt(D2[2,0]),np.sqrt(D2[0,1]))
star=sum(float(c)*np.prod([v**k for v,k in zip(dist+(sum(dist),),p)]) for p,c in odd.star(beta,q).items())
pre=gamma(sum(beta)-float(q))/pi**1.5
r=u[:,None];t=u[None,:]
a=np.broadcast_to(r,(len(u),len(u)))
b=(1-r)*t;c=(1-r)*(1-t)
s=np.stack((a,b,c),axis=-1)
Delta=.5*np.einsum('...i,ij,...j->...',s,D2,s)
val=np.einsum('i,j,ij->',wu,wu,np.prod(s**(np.asarray(beta)-1),axis=-1)*Delta**(float(q)-sum(beta))*(1-r))
assert abs(pre*val-star)<2e-8*abs(star)
print('STAR_NORMALIZED_BY_PI_Q_PLUS_3OVER2',star,pre*val,abs(pre*val-star),flush=True)
