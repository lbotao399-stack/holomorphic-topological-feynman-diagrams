import sys,json,hashlib
from pathlib import Path
import sympy as s
x,z,k,d,v,u=s.symbols('x z k d v u')
raw=Path(sys.argv[1]).read_bytes()
assert hashlib.sha256(raw).hexdigest()=='c181f3112f6b8b165727214f51c9a0273bb06851f09cc71fb8117cb155aeb413'
for j,T in enumerate(json.loads(raw)):
 U=sum(s.Rational(n,den)*x**ix*z**iz*k**ik for ((ix,iz,ik),n,den) in T)
 P=s.Poly(U.subs({x:1-d*u,z:1-d,k:(1-v)/2}),d,v)
 assert all(n>=j and n+m>=j+3 for n,m in P.monoms())
 assert s.factor(sum(c*v**m for (n,m),c in P.terms() if n==j)+2*(1+v)**2*v**3*(3,-7,-1,1)[j])==0
print('PASS fast-equal-ratio exact two-degree jet')
