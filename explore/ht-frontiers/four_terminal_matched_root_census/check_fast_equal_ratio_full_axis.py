import sys,json,hashlib
from pathlib import Path
import sympy as s
x,z,k,d,v,y=s.symbols('x z k d v y')
raw=Path(sys.argv[1]).read_bytes()
assert hashlib.sha256(raw).hexdigest()=='c181f3112f6b8b165727214f51c9a0273bb06851f09cc71fb8117cb155aeb413'
U=[]
for j,T in enumerate(json.loads(raw)):
 A=sum(s.Rational(n,den)*x**ix*z**iz*k**ik for ((ix,iz,ik),n,den) in T);U.append(A)
 P=s.Poly(A.subs({x:1-y,z:1-d,k:(1-v)/2}),d,v,y)
 assert all(n>=j and n+m>=2 and n+m+l>=j+3 for n,m,l in P.monoms())
 assert P.coeff_monomial((j,3,0))==-2*(3,-7,-1,1)[j]
 V=s.Poly(A,x)
 assert all(i>=j for (i,),co in V.terms())
A=U[0]
assert s.factor(A.subs({z:1,k:(1-v)/2})+6*(1+v)**2*v*v*x*x*(1-(1-v)*x))==0
VV=[s.cancel((-1)**j*A/x**j) for j,A in enumerate(U)]
const=-32*(k-1)**2*(2*k-1)*(z-1)
assert all(s.factor(P.subs(x,0)-q)==0 for P,q in zip(VV,[const,-2*const,0,0]))
print('PASS entire fast-equality positive/negative monomial cone')
