import sympy as S
from scipy.integrate import quad
import numpy as np
A,w,c,e,Z,ph=S.symbols('A w c e Z ph')
for sig in [-1,1]:
 for t in [-1,1]:
  M=S.Matrix([[0,Z,0,0,0],[0,0,-ph/c,ph/e,0],[-1,0,-(A-w)/(2*c),0,0],[-sig,0,0,-(A-sig*w)/(2*e),0],[-t,0,0,0,-(A-t*w)/(2*Z)]])
  assert S.simplify(M.det()-A*(1-sig)*ph*(A-t*w)/(4*c*e))==0
G=S.Matrix([[-1,0],[-1,0],[0,-1],[-1,1]])
C=S.Matrix([[-1,0,1,1],[-1,1,0,0]])
assert G.row_join(S.eye(4)[:,[1,3]]).det()==C[:,[1,3]].det()==-1
out=4/S.sqrt(S.pi); b=-16/S.sqrt(S.pi)*(S.sqrt(S.pi)/2)**2
assert S.simplify(b/out+S.pi)==0
assert S.simplify(-out*S.gamma(S.Rational(3,2))**2*S.sqrt(S.pi)/2+S.pi/2)==0
print("four symbolic outer determinants and both orientation multipliers pass")
def H(w):
 if w<0:return -H(-w)
 if w==0:return 0.
 a,b=1-w,1+w
 scale=max(1,w*w)
 def f(y):
  h=scale*y
  v,z=a*a+h,b*b+h
  return scale*h*(a/np.sqrt(v)-b/np.sqrt(z))/(v*z)**1.5
 return quad(f,0,np.inf,epsabs=1e-11)[0]
mass=-2*(quad(H,0,2,points=[1],epsabs=1e-8)[0]+quad(H,2,np.inf,epsabs=1e-8)[0])
assert abs(mass-4/3)<1e-7
assert abs(10000*H(100)+8/15)<1e-4
benchmark_transform=2*(quad(lambda w:H(w)*np.sin(np.pi*w/2),0,2,points=[1],epsabs=1e-8)[0]+quad(H,2,np.inf,weight='sin',wvar=np.pi/2,epsabs=1e-8)[0])
bench=np.pi**2*(-10/9+2*benchmark_transform/3)
assert bench < -2*np.pi**2/9
print("odd L1 mass",mass,"scaled tail",10000*H(100),"two-sine benchmark",bench)
