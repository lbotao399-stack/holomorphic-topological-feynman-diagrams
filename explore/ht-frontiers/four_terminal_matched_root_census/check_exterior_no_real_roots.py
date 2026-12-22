import sympy as s,json,hashlib,sys
from pathlib import Path
x,z,k=s.symbols('x z k')
raw=Path(sys.argv[1]).read_bytes()
assert hashlib.sha256(raw).hexdigest()=='c181f3112f6b8b165727214f51c9a0273bb06851f09cc71fb8117cb155aeb413'
U=[sum(s.Rational(n,d)*x**i*z**j*k**l for ((i,j,l),n,d) in L) for L in json.loads(raw)]
q=(1+z)/2; u=q*x; F=(1-z)**2*(1+z)
P=[F*x*x*(x-1)*(35*u*u-60*u+24)/4,F*x**3*(x-1)*(u-1)*(7*u-6),F*x**4*(x-1)*(u-1)**2,0]
assert all(s.factor(a.subs(k,s.Rational(1,2))-b)==0 for a,b in zip(U,P))
assert s.factor(U[3]+8*x**5*(k-1)**2*(2*k-1)*(z-1)**3*((1+z)*k*x-1)**2)==0
V=[s.cancel((-1)**j*A/x**j) for j,A in enumerate(U)]
assert all(s.fraction(v)[1]==1 for v in V)
a=-32*(k-1)**2*(2*k-1)*(z-1)
assert all(s.factor(v.subs(x,0)-b)==0 for v,b in zip(V,[a,-2*a,0,0]))
q=s.Rational(21,40)
assert (1+3*q/8)**2<s.Rational(3,2)
assert 2-3*q-9*q*q/8==s.Rational(1471,12800)
assert (35*q*q-60*q+24)>0 and (70*q-60)<0
print('PASS exterior physical sign coefficients and negative-tail moment bound')
from fractions import Fraction as F
from math import factorial
q=F(21,40)
assert (1+3*q/8)**2<F(3,2)
assert (4-5*q)/(1-q)>F(5,2)
assert sum(F(5,2)**j/factorial(j) for j in range(5))>10
u=q*(F(5,8)+9*q/64)
assert u==F(37569,102400)
L=(15*u*u-24*u+8)/4
assert L==F(2545590403,8388608000)
assert L-F(1,4)==F(448438403,8388608000)>0
print('PASS exact compact-negative exterior sign margins')
