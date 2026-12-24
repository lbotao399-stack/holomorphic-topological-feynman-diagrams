from fractions import Fraction as F
import sympy as S
import sys
u,B=S.symbols('u B',real=True)
q=1+u*u
assert S.expand(u*u*B*B+(B-q)**2-q*(B-1)**2-q*u*u)==0
H=F(1,100); c=F(1,4000)
assert 1-(1+H)/(1+(1-H)**2)>F(48,100)
assert (F(48,100)-H)/4>F(1,10)
assert 180*c<F(1,8)
assert F(88)*F(4,3)**12+F(32)*F(4,3)**11<4000
assert F(1,5)*(1-F(1,100))-2*F(1,100)/4>F(1,10)
r=[list(map(int,l.split())) for l in open(sys.argv[1])]
assert sum(a[-1] for a in r)==15842
for k,b,d,db,dd,p,q,cnt in r:
 assert min(b,d)>=18-k and min(db,dd)>=9 and min(p,q)>=5
 assert min(b,d)+min(F(k),F(9,2))-F(27,2)>=2
assert [9-k for k in (5,6,7)]==[4,3,2]
print("PASS: off-zero axis gap, moving angular cut constants and complete tail exponents")
