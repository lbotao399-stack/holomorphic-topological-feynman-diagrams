import numpy as np
from numpy.polynomial.legendre import leggauss
import mpmath as mp
mp.mp.dps=28
mass=mp.gamma(mp.mpf(".5"))**3*mp.gamma(2)/mp.gamma(mp.mpf("3.5"))
assert abs(mass-8*mp.pi/15)<mp.mpf("1e-25")
def branch(t):
 if t<mp.mpf('.1'):
  return mp.sqrt(2)*sum((-t/2)**n/mp.factorial(n)*(mp.mpf(1)/(2*n+1)-mp.mpf(1)/(2*n+3)) for n in range(30))
 h=mp.sqrt(t/2)
 return mp.sqrt(mp.pi/t)*mp.erf(h)*(1-1/t)+mp.sqrt(2)*mp.exp(-t/2)/t
equal=mp.quad(lambda t:t**mp.mpf("2.5")*mp.exp(-t)*branch(t)**3,[0,1,10,mp.inf])/mp.gamma(mp.mpf("3.5"))
def cube(n):
 x,w=leggauss(n); b=1/np.sqrt(2); x=b*(1+x)/2; w=b*w*(1-2*x*x)/2
 r=x*x
 return 8*np.sum(w[:,None,None]*w[None,:,None]*w[None,None,:]/(1+r[:,None,None]+r[None,:,None]+r[None,None,:])**3.5)
assert abs(cube(22)-float(equal))<1e-13
print("side-first mass:",mp.nstr(mass,25))
print("equal-cut mass, Laplace transform:",mp.nstr(equal,25))
print("equal-cut mass, independent direct cube:",format(cube(22),".16f"))
print("ratio:",mp.nstr(equal/mass,25))
