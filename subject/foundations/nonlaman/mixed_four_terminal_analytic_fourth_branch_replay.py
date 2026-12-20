import numpy as np
from math import *
from scipy.integrate import quad_vec
def eval(t):
 h=-t**-2;eps=h-9;c0=2**-1.5
 def out(y):
  th=sin(y)**2;W=2*th*(1-th);T=1-th/2;V=5-th;P=-eps*T;S=P-V
  def inn(r):
   x=sin(r);z=S*x*x;v=V+z;Q=(v-3)**2-h;k=(3*v+eps)*z/Q
   G=expm1(k)/k if k else 1;J=2*exp(k)-G
   return np.array([eps**2*2*sqrt(S)*x*z**1.5/Q**2.5*G,eps*J/Q**1.5])*W*c0
  # Jacobian after v=V+S sin^2 r gives dv/sqrt(P-v)=2 sqrt(S) sin r dr.
  b=[asin(sqrt(z/S)) for z in [1,t**-.5,t**-1,t**-1.5] if z<S]
  return quad_vec(inn,0,pi/2,epsabs=max(1e-19,t**3.5*1e-5),points=b)[0]
 return quad_vec(out,0,pi/2,epsabs=max(1e-19,t**3.5*2e-5))[0]
from scipy.special import beta
I=beta(.75,.75)/2; J=beta(.25,.25)/2
c0=2**-1.5
def g(y):
 th=sin(y)**2;T=1-th/2;V=5-th;W=2*th*(1-th)
 return W/sqrt(T)*np.array([I,J*(1/T+9-V)/4])
a,b=c0*quad_vec(g,0,pi/2)[0]
print("exact predictions",a,b,flush=True)
for t in [0.04,0.015,.006,.002,.0007,.0002]:
 C,K=eval(t)
 r1=(C/sqrt(t)-a)/t;r2=(K/t**2.5+a)/t
 print('independent complement',t,r1,r2,flush=True)
 assert t!=.0002 or max(abs(r1-b),abs(r2-b))<.12

