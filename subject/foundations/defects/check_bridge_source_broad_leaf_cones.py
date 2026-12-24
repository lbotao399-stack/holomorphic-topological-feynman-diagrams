import sympy as s
from fractions import Fraction as Q
mu,z,v=s.symbols('mu z v')
L=(-mu+z,mu+z,-z+v,-z-v)
P=lambda i,j:-(L[j]-L[i])*(L[i]**2+4*L[i]*L[j]+L[j]**2)/12
F=3*(P(0,1)+P(0,2)-P(0,3)+P(1,2)+P(1,3)-P(2,3))
T=3*mu**3/2+3*mu**2*v/2+v**3/2-6*mu*(z+v/2)**2-2*z**3
assert s.expand(F-T)==0
assert s.expand(T.subs(z,0)-((v-mu)**3/2+2*mu**3))==0
assert Q(3,2)-Q(3,2)/2-Q(1,2)/8-Q(6,16)-Q(2,8)==Q(1,16)
assert Q(24,23)**11<2
assert Q('0.01115')/(9*144**2)>Q(5,10**8)>Q(2,10**12)
# Two directed triangles separated by one bridge. C*T*J is independent
# of arbitrary bridge current for every diagonal time, exactly.
C=s.Matrix([[1,1,1,0,0,0,0],[0,0,0,1,1,1,0]])
D=s.diag(*s.symbols('t:7'))
J=s.zeros(7,1);J[6]=s.symbols('xi')
assert C*D*J==s.zeros(2,1)
print("Bridge kernel, exact normalized leaf cubic, complex-cone triangle and finite-width margins verified.")
