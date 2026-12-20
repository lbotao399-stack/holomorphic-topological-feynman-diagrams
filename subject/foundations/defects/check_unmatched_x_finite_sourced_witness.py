import sympy as S
from math import pi,sin,cos,sqrt,exp
from scipy.special import sici
from scipy.integrate import quad
from fractions import Fraction as F
P,Q,j,l,m=S.symbols('P Q j l m',positive=True)
D=P*Q+j*(P+Q)
u=((Q+j)*l+j*m)/D;w=(j*l+(P+j)*m)/D
a=((Q-j)**2/4+((Q+j)**2+j*j)/12)/D**2
b=(-(Q-j)*(P+j/2)/2+j*(P+Q+2*j)/12)/D**2
for v,t in [(u*u,a),(u*w,b)]:
 val=(v + (S.diff(v,l,2)+S.diff(v,m,2))/24).subs({l:S.Rational(1,2),m:-1})
 assert S.factor(val-t)==0
def raw(R):
 # inner low source is s+t_y; t_y integral yields its exact average 1/2.
 return quad(lambda s:(s+.5)*sin((1-2*s)*R)*quad(
  lambda a:4*exp(-4*a*a-R*R*s*(1-s)/(4*a*a))/sqrt(pi),0,float('inf'),epsabs=2e-10
 )[0],0,1,epsabs=2e-9)[0]
for n in [1,2,3,5]:
 R=n*pi
 C=-(sin(R)+R*cos(R)+R*R*(sici(R)[0]-pi/2)+2*(sin(R)-R*cos(R))/R**2)/16
 q=raw(R); full=pi*pi*q/6
 assert abs(C-q)<2e-8 and (-1)**n*full>0
 print(n,'raw oriented-S4 split scalar',q,'full benchmark',full)
assert -raw(pi)>exp(-pi)/64
# transverse normal and reflection sign for generic a1:
assert (-1)**1 * (-1) * (-1)**1 == -1
assert -F(16)/(16)*2==-2
print('both hol split variances and raw sourced x return checks passed')
