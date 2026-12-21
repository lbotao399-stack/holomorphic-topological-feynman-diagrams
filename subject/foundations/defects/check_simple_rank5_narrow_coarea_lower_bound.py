from fractions import Fraction as F
from itertools import combinations
import sympy as S
e_bound=F(11,4)
assert e_bound**5<200 and e_bound**2*6<50
assert 32**3<192**2
inv=10*125*192*160*200*4*50*32*2
assert F(1,inv)>F(1,10**14)
a,b,c,d,e,f=S.symbols('a b c d e f',positive=True)
C,J=S.symbols('C J',positive=True)
u=1/(a+C); tau=J*(a+C)
# Passive integral and original exterior normalized determinant: recover the known deleted law.
raw=(a*b*c*d*e*f)**S.Rational(3,2)*u**3*C/(tau*J**S.Rational(3,2)*2*S.pi*S.sqrt(a*C))
deleted=(b*c*d*e*f)**S.Rational(3,2)/(J*C)**S.Rational(5,2)
assert S.simplify(raw/(a*deleted)-C**3/(2*S.pi*(a+C)**4))==0
edges=list(combinations(range(4),2))+[(0,4),(4,1),(6,5),(5,0),(6,0)]
labels=[-1,-1,1,-1,-1,1,1,1,1,1,-1]
assert len(edges)==11
for v in range(6):
 assert S.prod(z for e,z in zip(edges,labels) if v in e)==(-1)**(1+sum(e[0]==v for e in edges))
sources=[F(-1,2),F(1,2),0,0,1,0,-1]
assert sum(sources)==0 and sources[0]-1==F(-3,2)
print('lower-bound arithmetic, active reference normalization, and all figure labels/sources pass')
