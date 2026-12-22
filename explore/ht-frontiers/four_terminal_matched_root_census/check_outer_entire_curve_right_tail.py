import sys,json,hashlib,sympy as s
from math import comb
from itertools import product
from pathlib import Path
raw=Path(sys.argv[1]).read_bytes()
assert hashlib.sha256(raw).hexdigest()=='c181f3112f6b8b165727214f51c9a0273bb06851f09cc71fb8117cb155aeb413'
x,z,k,y=s.symbols('x z k y');L=json.loads(raw)
U=[sum(s.Rational(n,d)*x**i*z**j*k**l for ((i,j,l),n,d) in a) for a in L]
def bern(P,domains):
 vs=(x,z,k,y)
 Q=s.Poly(s.expand(P.subs({p:l+(h-l)*p for p,(l,h) in zip(vs,domains)},simultaneous=True)),*vs)
 dd=Q.degree_list(); a=dict(Q.terms())
 for i,N in enumerate(dd):
  a={I:sum(a.get(I[:i]+(j,)+I[i+1:],0)*s.Rational(comb(I[i],j),comb(N,j)) for j in range(I[i]+1)) for I in product(*[range(d+1) for d in dd])}
 return min(a.values()),max(a.values()), min(c for I,c in a.items() if I[0]==3 and I[3]==3),dd
P=-sum(U[j]*y**(3-j) for j in range(4))
print(bern(P,[(0,1),(s.Rational(1,2),s.Rational(2,3)),(s.Rational(49,100),s.Rational(1,2)),(0,s.Rational(1,8))]))
