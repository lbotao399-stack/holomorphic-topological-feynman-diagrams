import sympy as s,json,sys,hashlib
from pathlib import Path
x,z,k,d,E,y=s.symbols('x z k d E y')
raw=Path(sys.argv[1]).read_bytes()
assert hashlib.sha256(raw).hexdigest()=='c181f3112f6b8b165727214f51c9a0273bb06851f09cc71fb8117cb155aeb413'
U=sum(s.Rational(n,m)*x**i*z**l*k**p for ((i,l,p),n,m) in json.loads(raw)[0])
P=s.Poly(U.subs({x:1-y,z:1-d,k:(1-E*d)/2}),d)
assert P.nth(0)==P.nth(1)==0
V=s.Poly(P.nth(2),y);T=s.Poly(P.nth(3),y)
a=E+s.Rational(1,2)
B=V.nth(1);C=T.nth(1)+T.nth(0)/2-s.Rational(3,2)*a*(V.nth(2)+B/2)+s.Rational(3,2)*a*B
assert V.nth(0)==0 and s.factor(B-(2*E+1)*(1-6*E)/2)==0
assert tuple(s.factor(c.subs(E,s.Rational(1,6))) for c in (V.nth(2),T.nth(0),T.nth(1),C))==(s.Rational(46,3),-s.Rational(4,9),17,s.Rational(13,9))
print('PASS zero-phase fixed-x jets and δ log layer coefficient')
