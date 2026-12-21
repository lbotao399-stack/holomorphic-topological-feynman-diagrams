import sympy as S
x,A,d=S.symbols('x A d',positive=True)
O=S.exp(-x)-S.exp(-2*x)
W=S.expand((S.exp(-A)-S.exp(-x))*O)
data=S.integrate((d-x)*W,(x,0,d))
assert S.simplify(S.diff(data,d,2)-W.subs(x,d))==0
# The independent synthetic old law delta_1 - delta_2 has isolated zeros
# and a truly periodic mathematical null condition before the physical h(0) limit.
n=S.symbols('n',integer=True)
z=S.symbols('z',real=True)
M=1-S.exp(S.I*z*S.log(2))
assert S.simplify(M.subs(z,2*S.pi*n/S.log(2)))==0
assert S.simplify(M.diff(z).subs(z,2*S.pi*n/S.log(2)))==-S.I*S.log(2)
print('fixed-anchor derivative and synthetic signed Mellin zeros pass')
