"""Illustrative numerical check of the rigorous x-ear logarithm, no role in proof."""
import numpy as np
from scipy.special import roots_legendre
from scipy.integrate import quad

def gl(n):
  a,w=roots_legendre(n)
  return (a+1)/2,w/2
s,sw=gl(40); y,yw=gl(100)
s=s[:,None]; sw=sw[:,None]; y=y[None,:];yw=yw[None,:]
rds=np.sqrt(s*(1-s))

def radial_difference(u,v):
  dh=max(1.,u*u)
  h=dh*y/(1-y)
  jac=dh/(1-y)**2
  d0=1-u;d1=1+u
  D0=d0*d0+h;D1=d1*d1+h
  B=d0/np.sqrt(D0)-d1/np.sqrt(D1)
  m0=1-s+s*u;m1=1-s-s*u
  a0=v*rds*np.sqrt(D0);a1=v*rds*np.sqrt(D1)
  E0=np.exp(-a0);E1=np.exp(-a1)
  C0=np.expm1(-a0)-2*E0*np.sin(v*m0/2)**2
  C1=np.expm1(-a1)-2*E1*np.sin(v*m1/2)**2
  diff=h*(s+.5)*(d0/np.sqrt(D0)*C0-d1/np.sqrt(D1)*C1)
  diff-=v*h*h*(s*s+s+1/3)/4*(E0*np.sin(v*m0)/np.sqrt(D0)-E1*np.sin(v*m1)/np.sqrt(D1))
  return np.pi**2/16*np.sum(jac*yw*sw*B/(D0*D1)**1.5*diff)

for v in [1e-3,1e-4,1e-5,1e-6]:
  C=2*(quad(lambda u:radial_difference(u,v),0,1,epsabs=1e-12)[0]+quad(lambda u:radial_difference(u,v),1,2,epsabs=1e-12)[0])
  # log radial chart, upper cutoff so remaining 1/u^2 difference is negligible for this check.
  D=2*quad(lambda t:radial_difference(np.exp(t),v)*np.exp(t),np.log(2),np.log(3000/v),epsabs=v*2e-6,limit=1000)[0]
  val=(C+D)/(v*np.log(1/v))
  print(f"v={v:.0e}  (S(v)-S(0))/(v log(1/v))={val:.8f}  target={-np.pi**3/60:.8f}")
  assert abs(val+np.pi**3/60)<.075
