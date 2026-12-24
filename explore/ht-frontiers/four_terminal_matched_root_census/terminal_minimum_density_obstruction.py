from pathlib import Path
import sys,hashlib
from math import comb
from itertools import product
raw=Path(sys.argv[1]).read_bytes()
assert hashlib.sha256(raw).hexdigest()=='b7fd6703acb842f6a82f8b3a654235fd26fd217cfb2b1096e00c421f45e6a83c'
exec(raw.decode().split('print("prek"')[0])
Z,_=s.fraction(s.factor(d(B)-A));z=s.symbols('z'); Z=sum(c*z**(5-i) for (i,),c in s.Poly(Z,bs).terms())
def bern(z0,z1,t0,t1,x0,x1):
 P=s.Poly(Z.subs({z:z0+(z1-z0)*z,t:t0+(t1-t0)*t,x:x0+(x1-x0)*x}),x,z,t)
 dd=P.degree_list(); a=dict(P.terms())
 for i,N in enumerate(dd):
  a={I:sum(a.get(I[:i]+(j,)+I[i+1:],0)*s.Rational(comb(I[i],j),comb(N,j)) for j in range(I[i]+1)) for I in product(*[range(d+1) for d in dd])}
 return min(a.values()), max(a.values()), len([c for c in a.values() if c<0])
lo,hi,n=bern(s.Rational('.7605458311'),s.Rational('.7605458312'),s.Rational('.6'),s.Rational('.6'),s.Rational('.49'),s.Rational('.49'))
print(lo,hi,n)
assert hi<-s.Rational(7,50)
print('PASS Z<−.14 at x=.49 on exact t=.6 finite-fold z box')
floors=[bern(s.Rational('.649618'),s.Rational('.661912'),s.Rational('.11'),s.Rational('.15'),s.Rational(i,4),s.Rational(i+1,4))[0] for i in range(4)]
assert min(floors)>0
print('PASS first terminal slab strict Z>0',min(floors))
