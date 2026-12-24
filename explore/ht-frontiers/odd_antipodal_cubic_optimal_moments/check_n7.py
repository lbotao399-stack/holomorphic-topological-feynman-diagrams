from fractions import Fraction as F
from math import isqrt
D=1<<96
def root(q):
 n=isqrt(q*D*D);return F(n,D),F(n+1,D)
def a(x,y):return x[0]+y[0],x[1]+y[1]
def s(c,x):
 if c>=0:return c*x[0],c*x[1]
 return c*x[1],c*x[0]
def sumI(*xs):
 z=(F(0),F(0))
 for x in xs:z=a(z,x)
 return z
def mul(x,y):
 w=[p*q for p in x for q in y];return min(w),max(w)
X,Y,Z,W=map(root,(17,65,5,37))
B=sumI((F(69),F(69)),s(-4,X),s(-8,Y),s(6,Z),s(6,W))
S=sumI(s(F(1,2),X),s(F(1,2),Y),s(F(3,2),Z),s(F(1,2),W))
T=sumI((F(-504),F(-504)),s(16,X),s(64,Y),s(12,Z),s(36,W))
raw=a(mul(B,S),T)
assert 37<B[0]<=B[1]<39 and 797<raw[0]<=raw[1]<798
assert F(41,1)<8+30*root(2)[0]
assert F(41,1)>B[1] and F(-56,17)<B[0]
assert F(4+8,2)==F(3*2+6,2)==6
assert F(3+1,2)+F(3,2)==F(7,2)
assert F(15,8)*F(32,15)*F(1,32)*F(1,60)==F(1,480)
print('PASS distinct N7 cubic sign, derivative range and exact leading-log scalar')
