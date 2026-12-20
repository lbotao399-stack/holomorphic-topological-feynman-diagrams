"""Exact beta jump and explicit genuinely mixed-sourced witness budget."""
import sympy as S
import math
import numpy as np
from scipy.special import hyp2f1
from scipy.integrate import quad

f=S.symbols('f')
P=(f+1)**2*(f-1)
jump=-S.integrate(P,(f,-1,1))
assert jump==S.Rational(4,3)
left=S.integrate(P,(f,0,1))+S.Rational(1,4)
right=S.integrate(P,(f,0,-1))+S.Rational(1,4)
assert (left,right)==(-S.Rational(2,3),S.Rational(2,3))
print("Exact mixed step limits and jump:",left,right,jump)
delta=.001
var=128*delta/(2-delta)
target=-2*math.pi**1.5/3
raderr=math.pi**1.5/4*var
# Uniform parity/Laplace/volume estimate in the accompanying proof.
C=8*8*3*36*2*16*100**2*(math.sqrt(32*math.pi)**6)*32*4e3*1e7
assert C<1e29
W=1e32
assert abs(target)>raderr+1e29/W
print("Imaginary jump target",target,"; radial regular bound",raderr,
      "; localized modulation bound",1e29/W,"; conservative envelope",C)
def ker(u):
    z=(1-u)/(1+u); r=abs(z)
    sign=1 if z>0 else -1
    if r<1e-9:
        return -2*sign/3
    h=1-r*r
    return sum(c*(sign**(4-j)*hyp2f1(j/2,1,3,h)
                -sign**(3-j)*(1 if j==3 else r*r*hyp2f1((j+3)/2,1,3,h)))
               for j,c in enumerate((1,1,-1,-1)))/4
def bumpprime(t):
    if abs(t)>=1: return 0.
    z=1/(1-t*t)
    return -2*t*z*z*np.exp(1-z)
raw=sum(quad(lambda t:bumpprime(t)*ker(1+delta*t),a,b,epsabs=1e-9)[0]
        for a,b in ((-1,0),(0,1)))
got=np.pi**1.5*raw/2
print("Independent scalar-bump quadrature, imaginary coefficient:",got)
assert abs(got-target)<raderr
