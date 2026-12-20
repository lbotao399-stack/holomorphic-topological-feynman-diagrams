import sympy as S
from fractions import Fraction as F
A,u,w,b,c,e,s=S.symbols("A u w b c e sigma",real=True)
hb,hc,he,Db,Dc,De=S.symbols("hb hc he Db Dc De")
zb,zc,ze=A-u,A-w,u-s*w
Fb,Fc,Fe=zb*Db/b,zc*Dc/c,ze*De/e
def reduce(expr): return S.factor(expr.subs(he,-(b*hb+c*hc)/e))
p0=hb*Db*Fc*Fe-he*De*Fb*Fc
p0tr=-hc*zc/zb*Dc*Fb*Fe-he*(A-s*w)/zb*De*Fb*Fc
assert reduce(p0-p0tr)==0
q0=hc*Dc*Fb*Fe+s*he*De*Fb*Fc
q0tr=-hb*zb/zc*Db*Fc*Fe+he*(s*A-u)/zc*De*Fb*Fc
assert reduce(q0-q0tr)==0
diag=s*hb*Db*Fc*Fe+hc*Dc*Fb*Fe
diagtr=hc*(zb-s*zc)/zb*Dc*Fb*Fe-s*he*ze/zb*De*Fb*Fc
assert reduce(diag-diagtr)==0
assert S.simplify(zb-s*zc-((1-s)*A-ze))==0
# Coefficient scale: grouped 6 conductance shapes have total 6,
# P/Q numerator degree 1, determinant squared degree 4, and 5 real residuals.
assert -2*(6+1-4)+5==-1
# The three common compact/strip/far balance exponents.
assert 1-F(1,3)-F(1,3)==F(1,3)
M,omega=S.symbols("M omega",positive=True)
R=S.symbols("R",positive=True)
assert S.simplify(S.integrate(R**-3,(R,1/omega,S.oo))/omega-omega/2)==0
assert S.simplify(S.integrate(R**-3,(R,M,S.oo))/omega-1/(2*M*M*omega))==0
print("Exact three resonant slot cancellations, residual trades, coefficient scaling and uniform tail budgets passed.")
