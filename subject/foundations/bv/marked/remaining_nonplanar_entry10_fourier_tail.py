from math import sqrt,pi,exp,cos,fsum
from scipy.integrate import quad
def mode(r,h,m,N):
 c=[1.]
 for j in range(1,N+m+1):c.append(c[-1]*(2*j-1)/(2*j))
 return fsum(c[j]*c[j+m]*r**(2*j+m)/h for j in range(N+1))
for rho,sig,s,t in [(0.3,0.7,0.1,0.6),(1.,1.03,0.1,0.107),(1.,1.,0.1,0.1003),(0.,1.,0.,0.7)]:
 d=sqrt((rho-sig)**2+(s-t)**2); D=sqrt((rho+sig)**2+(s-t)**2)
 h=(D+d)/2;r=(D-d)/(D+d)
 for m in range(17):
  actual=quad(lambda a: cos(m*a)/sqrt(d*d+4*rho*sig*__import__('math').sin(a/2)**2),0,pi,epsabs=1e-11,limit=1000)[0]/pi
  N=64; z=mode(r,h,m,N)
  err=r**(2*N+2+m)/(h*(N+2)*(1-r*r))
  assert z-3e-12 <= actual <= z+err+3e-12,(rho,m,z,actual,err)
  assert abs(mode(r,h,m,40000)-actual)<1e-10,(rho,m,actual)
print("68 mode comparisons, 4 shapes, including near coincidence and axial endpoint")
