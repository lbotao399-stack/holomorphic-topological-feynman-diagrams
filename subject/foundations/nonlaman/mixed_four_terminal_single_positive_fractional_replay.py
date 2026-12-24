from math import *
import numpy as np
from scipy.integrate import quad, quad_vec
from scipy.special import beta as betafun
from scipy.special import roots_jacobi
a,b,c=1.,2.,3.; term=(0.,); E=(b*b-a*a)**1.5*(c*c-a*a)**.5
q,w=roots_jacobi(32,-.5,.5); q=(q+1)/2;w=w/2
def gfun(k):
 L=g1=g2=0.
 for ti in term:
  x=ti-k
  if abs(x)<1e-4:
   L+=ti+log1p(-x/2+x*x/6-x*x*x/24)
   g1+=.5-x/12+x*x*x/720
   g2+=1/12-x*x/240
  else:
   L+=ti+log(-expm1(-x)/x)
   r=exp(-x)
   g1+=-r/(1-r)+1/x
   g2+=1/(x*x)-r/(1-r)**2
 return exp(L),g1,g2
def run(R):
 eps=-R*R-a*a;h=-R*R
 total=np.zeros(3)
 for th,wt in zip(q,w):
  Z0=(a+b)*th+(a+c)*(1-th); T0=th/(b-a)+(1-th)/(c-a)
  def fun(u,Zfix=None):
   U=u/R; T=u*T0/R;Z=(1-u*Z0/R if Zfix is None else Zfix);D=1-2*a*U-eps*U*U;P=1-eps*T
   if Z<=0:return np.zeros(3)
   kap=(a+eps*U)*Z/D
   G,g1,g2=gfun(kap)
   A0=eps*(a+b)*(a+c)*u/(R*R)*sqrt((a+b)/(a+c))*sqrt(P)*Z**1.5/(E*D**2.5)
   out=R**2*A0*G
   a1=1/eps-T/(2*P)+2.5*U*U/D
   a2=-1/eps**2-T*T/(2*P*P)+2.5*U**4/D**2
   k1=Z*U*(1-a*U)/D**2;k2=2*U*U*k1/D
   c1=a1+g1*k1
   c2=a2+a1*a1+2*a1*g1*k1+(g2+g1*g1)*k1*k1+g1*k2
   Tk=D*(1+2*kap*g1)/(2*eps*Z**2)
   rr=(1+4*h*c1+4*h*h*c2/3-2*h*Tk/3)/R**2
   return out*np.array([R**(-1.5),rr*sqrt(R),Tk])
  end=R/Z0
  mid=.85*end
  opts=sorted(x for x in [0.,1/R,5/R,.5,1.,1.5,3.,10.,100.,1000.,mid] if x<=mid)
  part=sum((quad_vec(fun,i,j,epsabs=1e-9,epsrel=1e-9)[0] for i,j in zip(opts,opts[1:])),np.zeros(3))
  part+=quad_vec(lambda y:2*y*fun(end-y*y,y*y*Z0/R),0,sqrt(end-mid),epsabs=1e-9,epsrel=1e-9)[0]
  total+=wt*part
 return total
I=betafun(.75,.75)/2; J=betafun(.25,.25)/2
x0=I*sum(wt*sqrt(th+(1-th)/2) for th,wt in zip(q,w))/sqrt(2)
x1=J/4*sum(wt*sqrt(th+(1-th)/2)*(1/(th+(1-th)/2)-1+th) for th,wt in zip(q,w))/sqrt(2)
A=x0/4;B1=-5*x1/12
print('predicted C0,C1 and rho0,rho1',-x0,-x1,A,B1)
for R in [80.,320.,1280.,5120.,20480.]:
 C,D,Kp=run(R)
 print(R,C,R*(C+x0),D,R*(D-A))

