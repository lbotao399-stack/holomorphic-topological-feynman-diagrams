import numpy as np
import cmath as cm
from math import pi,sqrt,prod
from scipy.integrate import quad_vec
from scipy.special import roots_jacobi
a,b,c=1.,2.,3.; bet=np.array([1,1j,-2-2j])/100
aend=np.array([3.,0.,0.]);cs=1/sqrt(2);r0=.1
q,w=roots_jacobi(28,-.5,.5);q=(q+1)/2;w=w/2
def power(z,p,ref=None):
 arg=np.angle(z)
 if ref is not None: arg+=2*pi*round((ref-arg)/(2*pi))
 return cm.exp(p*(np.log(abs(z))+1j*arg))
def phase(kappa,AR2):
 L=-AR2; L1=L2=0j
 for b0,p in zip(bet,aend):
  x=b0*(p-kappa)
  if abs(x)<1e-4:
   L+=b0*kappa+cm.log(1+x/2+x*x/6+x**3/24)
   L1+=b0*(.5-x/12+x**3/720)
   L2+=b0*b0*(1/12-x*x/240)
  elif x.real>=0:
   y=cm.exp(-x); L+=b0*p+cm.log(-np.expm1(-x)/x)
   L1+=b0*(1/x-y/(1-y))
   L2+=b0*b0*(1/x**2-y/(1-y)**2)
  else:
   y=cm.exp(x); L+=b0*kappa+cm.log(np.expm1(x)/x)
   L1+=b0*(1/x-1/(y-1))
   L2+=b0*b0*(1/x**2-y/(y-1)**2)
 return cm.exp(L),L1,L2
def solve(deg,r):
 p=deg*pi/180;R=r*cm.exp(1j*p);h=-R*R; ep=h-a*a
 sel=np.real(bet*cm.exp(1j*p))<0
 A=-sum(bet[sel]);AR2=A*R/2
 sqrtA=cm.sqrt(A*cm.exp(1j*p))*cm.exp(-1j*p/2)
 integ=sum(wt*sqrt(th+(1-th)/2)*cm.exp(-A*(3*th+4*(1-th))/2) for th,wt in zip(q,w))
 pred=2*sqrt(2*pi)*(-1)**sum(sel)*cm.exp(sum(bet[~sel]*aend[~sel]))*integ*cs/(prod(bet)*sqrtA)
 T=np.zeros((3,2),complex)
 for th,wt in zip(q,w):
  Tu=th+(1-th)/2;Vu=3*th+4*(1-th)
  def local(U,dU,phP=None,phD=None,Zfix=None):
   Z=(1-U*Vu if Zfix is None else Zfix); D=1-2*a*U-ep*U**2; P=1-ep*U*Tu
   k=(a+ep*U)*Z/D
   G,q1,q2=phase(k,AR2)
   L=ep*cs*U*dU*power(P,.5,phP)*power(Z,1.5)*power(D,-2.5,phD)
   u1=1/ep-U*Tu/(2*P)+2.5*U**2/D
   u2=-1/ep**2-U**2*Tu**2/(2*P**2)+2.5*U**4/D**2
   k1=Z*U*(1-a*U)/D**2;k2=2*U*U*k1/D
   c1=u1+q1*k1
   c2=u2+u1*u1+2*u1*q1*k1+(q2+q1*q1)*k1*k1+q1*k2
   tk=D*(1+2*k*q1)/(2*ep*Z**2)
   return np.array([R**3*L*G,R*L*G*(1+4*h*c1+4*h*h*c2/3-2*h*tk/3)])
  fs=[lambda u:local(u/R,1/R),lambda ang:local(r0*cm.exp(1j*ang),1j*r0*cm.exp(1j*ang),2*p+ang,2*p+2*ang),lambda t:local(1/Vu-(1/Vu-r0)*t*t,2*(1/Vu-r0)*t,2*p,2*p,(1-r0*Vu)*t*t)]
  opts=[[0,.5,1,1.5,3,r*r0],[-p,0],[0,1]]
  for i in range(3):
   T[i]+=wt*sum((quad_vec(fs[i],m,n,epsabs=1e-7)[0] for m,n in zip(opts[i],opts[i][1:])),np.zeros(2,complex))
 print(deg,r,'scaled ratios',T.sum(axis=0)/np.array([-pred,-pred*A*A/12]),'arc+terminal abs',np.abs(T[1:]).sum(axis=0))
for deg in [-120,135]:
 for r in [1500.,6000.,24000.]:solve(deg,r)
