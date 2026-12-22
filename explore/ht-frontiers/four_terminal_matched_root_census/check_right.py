import sympy as s,json,hashlib,sys
from pathlib import Path
x,z,k,d,u,E=s.symbols('x z k d u E')
raw=Path(sys.argv[1]).read_bytes()
assert hashlib.sha256(raw).hexdigest()=='c181f3112f6b8b165727214f51c9a0273bb06851f09cc71fb8117cb155aeb413'
target=[
 -(2*E+1)*(6*E**2+6*E*u+3*E-u)/2,
 (28*E**3+48*E**2*u+28*E**2+24*E*u**2+28*E*u+7*E+4*u**2+2*u)/2,
 -(2*E+2*u+1)*(-2*E**2+4*E*u-E+2*u**2+u)/2,
 -E*(2*E+2*u+1)**2/2
]
for j,L in enumerate(json.loads(raw)):
 A=sum(s.Rational(n,den)*x**i*z**v*k**l for ((i,v,l),n,den) in L)
 P=s.Poly(A.subs({x:1-u*d,z:1-d,k:(1-E*d)/2}),d)
 assert A.subs({x:1,k:s.Rational(1,2)}).expand()==0
 if j==3: assert A.subs(k,s.Rational(1,2)).expand()==0
 assert min(i[0] for i in P.monoms())==j+3
 assert s.factor(P.nth(j+3)-target[j])==0
assert s.factor(sum(target)-(-2*u**3+4*E*u**2+(2*E+1)*(6*E+1)*u+2*E*(2*E+1)**2))==0
print('PASS four corner jets and unit-phase combination')
