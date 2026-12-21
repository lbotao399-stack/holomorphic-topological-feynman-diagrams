import sympy as s
from fractions import Fraction as F
Q=s.Rational
def B(a,b): return s.simplify(s.gamma(a)*s.gamma(b)/s.gamma(a+b))
I_N=3*B(Q(3,2),Q(7,2))
I_D=3*(B(Q(3,2),Q(7,2))-B(Q(5,2),Q(5,2)))
A_N=2*B(Q(3,2),4)
A_D=10*B(Q(5,2),5)
B_N=2*B(Q(3,2),5)
B_D=10*B(Q(5,2),4)
c=10/(9*s.pi)
CN=s.simplify(c*s.sqrt(s.pi)*I_N*A_N)
CD=s.simplify(c*s.sqrt(s.pi)*I_D*A_D)
LN=s.simplify(2*c*I_N*B_N)
LD=s.simplify(4*c*I_D*B_D)
assert CN==5*s.sqrt(s.pi)/189 and CD==80*s.sqrt(s.pi)/9009
assert s.cancel(CD/CN)==Q(48,143)
assert LN==Q(80,2079) and LD==Q(520,9009)
assert (LD-LN/2)/Q(5,63)==Q(16,33)
x=s.symbols('x')
w=(1-2*x)*(1-x)
assert s.integrate(w*x*x,(x,0,Q(1,2)))/s.integrate(w,(x,0,Q(1,2)))==Q(7,200)
assert Q(16,33)*Q(7,200)==Q(14,825)
print('exact Gaussian/Beta checks',CN,CD,CD/CN,LN,LD,(LD-LN/2)/Q(5,63))
# Numerical independent compact active-sector quadrature sanity check only.
import numpy as np
from scipy.special import roots_legendre
def avg(n,R):
  L,w=roots_legendre(n);x=(L+1)/2;w=w/2
  t=x[:,None,None]; omega=x[None,:,None]
  k=np.sqrt((1-t)/t)
  a=np.arctan(k)
  out=np.zeros(2)
  for lo in (a,a+np.pi):
    th=lo+np.pi*x[None,None,:]
    A=np.cos(th)*k; B=np.sin(th)
    def f(z):return np.sqrt(omega)*z/np.sqrt((1-omega)*(1-t)+omega*z*z)
    mass=w[:,None,None]*w[None,:,None]*w[None,None,:]*3*(1-t)**2*4*(1-omega)**3
    m=np.sign(A-B)*(np.exp(-(R*(A+B)/(A-B))**2) if R else 1)
    out+=np.array([(mass*m*(f(A)+f(-B))).sum(),(mass*m*(f(A)-f(-B))).sum()])/2
  return 5*out/36
for r in (0,.1,1,5):
  n,d=avg(120,r)
  print('diagnostic R NN DD ratio',r,n,d,d/n)
assert abs(avg(120,0)[1]-5/126)<2e-5
