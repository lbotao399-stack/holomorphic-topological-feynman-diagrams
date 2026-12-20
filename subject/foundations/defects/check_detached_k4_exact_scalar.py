import mpmath as M
from fractions import Fraction as F
from itertools import product
import sympy as S
M.mp.dps=65
f=lambda d:(d-M.sin(d)*M.cos(d))/M.sin(d)**3*((1+M.cos(d)**2)*M.log(M.cot(d/2))-M.cos(d))
r=M.quad(f,[M.mpf('1e-22'),M.mpf('0.01'),M.mpf('.3'),M.pi/2])
assert abs(r-M.pi/2)<M.mpf('1e-18')
a,B,c,d,e,f0,F0,D,x,y,m,R=S.symbols('a B c d e f F D x y m R',positive=True)
g=S.symbols('a:f',positive=True)
b,c,d,e,f0=g[1:]
S0=S.Matrix([[b+c,0,-b,-c],[0,d+e,-d,-e],[-b,-d,b+d+f0,-f0],[-c,-e,-f0,c+e+f0]])
lhs=S0[1:,1:].det().subs({b:B*x,d:B*(1-x),c:(1-B)*y,e:(1-B)*(1-y)},simultaneous=True)
m=B*x+(1-B)*y
want=B*(1-B)*(B*x*(1-x)+(1-B)*y*(1-y))+f0*m*(1-m)
assert S.expand(lhs-want)==0
q=S.symbols('q');p=q*q/2-q**3/3
assert S.expand(p+p.subs(q,1-q))==S.Rational(1,6)
vals={F(A*B)+F(C*(A-B)-(A+B),4) for A,B,C in product([1,-1],repeat=3)}
assert vals=={F(1,2),F(-1,2),F(3,2),F(-3,2)}
print("independent endpoint integral",r,"; exact tree polynomial, symmetry average and all eight ratios verified")
