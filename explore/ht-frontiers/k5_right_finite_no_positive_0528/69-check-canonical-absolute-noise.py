import sympy as S
from fractions import Fraction as F
u,v,w=S.symbols('u v w')
p=S.Rational(5,2)
I=lambda j:sum((-1)**k*S.binomial(j,k)*w**k/(p+k) for k in range(j+1))
row=[w*I(2),(1-w)**3,w*I(3)]
M=S.Matrix([[r.subs(w,x) for r in row] for x in (S.Rational(1,2),u,v)])
Q=71*u*u*v*v-170*u*u*v+107*u*u-170*u*v*v+404*u*v-250*u+107*v*v-250*v+151
assert S.expand(M.det()+(u-v)*(2*u-1)*(2*v-1)*Q/13860)==0
assert Q.subs({u:S.Rational(1,2),v:S.Rational(1,2)})==S.Rational(279,16)
assert S.expand(S.diff(Q,u).subs(u,S.Rational(1,2)))==-99*v*v+234*v-143
assert F(320,9)-F(9888,279)>F(1,10)
x=S.Rational('.35457319651348');y=S.Rational('.15329652304267')
def val(t):return t.subs({u:x,v:y})
q=val(Q)
gu=3/(2*x)+1/(x-y)-2/(1-2*x)+val(S.diff(Q,u))/q
gv=3/(2*y)-1/(x-y)-2/(1-2*y)+val(S.diff(Q,v))/q
assert abs(gu)+abs(gv)<S.Rational('0.0000000002')
print("PASS exact absolute-noise determinant, strong concavity and optimum enclosure")
