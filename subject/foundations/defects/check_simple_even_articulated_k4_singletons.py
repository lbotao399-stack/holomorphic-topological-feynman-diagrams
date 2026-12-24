import sympy as S
import mpmath as mp
from fractions import Fraction as F
A,x,t,s=S.symbols('A x t s', positive=True)
v=(A-x)/S.sqrt(t)
w=(A+x)/S.sqrt(s)
a=t/(t+s)
Q=S.Matrix([v,w,a]).jacobian([x,t,s])
assert S.simplify(Q.det()+A/(S.sqrt(t*s)*(s+t)**2))==0
normal=S.Matrix([[1,0,0,0]])
ext=S.zeros(3,1).row_join(Q)
Ma=(-normal).col_join(ext)
Mb=ext[:1,:].col_join(normal).col_join(ext[1:,:])
assert S.simplify(Ma.det()-Mb.det())==0
assert S.simplify(Ma.det())!=0
mp.mp.dps=55
for y in (mp.mpf(0), mp.mpf(1)/4, -mp.mpf(3)/5):
    am,ap=1-y,1+y
    av=mp.quad(lambda phi: am**2*mp.sin(phi)**2/(am**2*mp.sin(phi)**2+ap**2*mp.cos(phi)**2),[0,mp.pi/2])*2/mp.pi
    assert abs(av-am/2)<mp.mpf('1e-53')
for k in (2,4,6):
    assert (6*k+3)-(3*k+2)==3*k+1
delta=F(1,2)
assert (delta-delta**2/3)/(4*6**2)==F(5,1728)
print('orientation, Gaussian angular profile, slots and finite benchmark pass')
