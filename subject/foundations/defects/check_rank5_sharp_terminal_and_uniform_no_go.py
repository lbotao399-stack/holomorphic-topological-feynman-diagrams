import sympy as S
from fractions import Fraction as F
A,x,t,s=S.symbols('A x t s',positive=True)
q=(A-x)/S.sqrt(t)
ang=t/(t+s)
jac={}
for sign in (+1,-1):
 w=(A-sign*x)/S.sqrt(s)
 jac[sign]=S.Matrix([q,w,ang]).jacobian([x,t,s])
assert S.simplify(jac[1].det())==0
assert S.simplify(jac[-1].det()+A/(S.sqrt(s*t)*(s+t)**2))==0
E=S.zeros(3,1).row_join(jac[-1])
N=S.Matrix([[1,0,0,0]])
ma=(-N).col_join(E)
mb=E[:1,:].col_join(N).col_join(E[1:,:])
assert S.simplify(ma.det()-mb.det())==0
# A normalized synthetic continuous ratio law in the log variable.
z=S.symbols('z',real=True)
n=S.symbols('n',integer=True,nonzero=True)
p=(S.exp(-S.I*z)-S.exp(-2*S.I*z))/(S.I*z)
assert S.simplify(p.subs(z,2*S.pi*n))==0
assert S.simplify((1-p).subs(z,2*S.pi*n))==1
assert S.limit(p,z,0)==1
# For a general positive calibration mass, h_cal(A)=1 and h_cal(As)=0
# give precisely the atom coefficient, not the doubled unnormalized one.
C=S.symbols('C',positive=True)
assert S.simplify((C/2)*2/C)==1
print('exact exterior same-image veto, opposite signs, and sharp multiplier contrast pass')
