import sympy as S
from fractions import Fraction as F
x,z,L=S.symbols('x z L')
f=((4*z*z-6*z+2)*L-5*z*z+2*z)/(4*z*z)
g=(10*z*z-4*z-(3*z-2)**2*L)/(4*z**3)
assert S.simplify((4*x*x*z*f+2*x*x*z*z*g+x*x*z*L/2).subs(z,1-x*x))==0
assert 8*(F(3,8)*F(2,15)+F(16,225))+F(16,225)==F(26,25)
assert sum(F(1,k) for k in range(1,16))-4*F(7,10)>F(1,2)
Blo=F(16,15)*(F(69,100)+F(1,2)-1)-F(196,225)
Jlo=F(16,15)*4*F(69,100)-F(112,225)
assert Blo+Jlo>F(5,3)
assert F(191,100)-F(11,20)<F(5,3)
print("exact ray sign bounds, ordinary/split cancellation and constant 26/25 passed")

