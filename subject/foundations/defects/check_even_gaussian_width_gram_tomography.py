from fractions import Fraction as F
import mpmath as m
import sympy as S
m.mp.dps=55
# Synthetic finite signed measure, intentionally not a quadrature of the graph.
def B(s): return 2*m.exp(-s)-m.exp(-3*s)
A,delta=m.mpf(2),m.mpf('1.1')
Ls=[m.mpf('0.37'),m.mpf('1.1'),m.mpf('2.5')]
def K(d,L,M):
    return m.quad(lambda x: (1-x/d)*(1-x/A)*B((x/L)**2)*B((x/M)**2)/(2*A),[0,d])
G=m.matrix([[K(delta,L,M) for M in Ls] for L in Ls])
assert min(m.eigsy(G,eigvals_only=True))>0
for L in Ls:
    z=m.diff(lambda d: 2*A*d*K(d,L,L),delta,2)
    assert abs(z-(1-delta/A)*B((delta/L)**2)**2)<m.mpf('1e-52')
t=m.mpf(20)
flux=B(m.exp(2*t))-B(m.exp(-2*t))
assert abs(flux+1)<m.mpf('1e-16')
L=[F(1,2),F(2,3),F(7,3)]
assert S.Matrix([[S.Rational(y)**i for y in L] for i in range(3)]).det()!=0
print('Gaussian Gram, Volterra derivatives, signed log flux and Vandermonde pass')
