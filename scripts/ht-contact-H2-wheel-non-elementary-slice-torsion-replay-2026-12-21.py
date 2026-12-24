from fractions import Fraction as F
import sympy as S
w,t,X=S.symbols('w t X');d=1001
P=w*(w-1)*(20*w*w-22*w-5)
f=(20*w*w-22*w-5)/(2*(-6*w*w+5*w+4))
E=S.factor(((8*t+5)*(6*t+7)).subs(t,f))
assert S.cancel(E-w*(w-1)*(18*w-13)*(50*w-63)/((2*w+1)**2*(3*w-4)**2))==0
assert P.subs(w,S.Rational(13,18))!=0 and P.subs(w,S.Rational(63,50))!=0
assert [P.subs(w,a) for a in (S.Rational(7,8),S.Rational(9,4),S.Rational(-1,2),S.Rational(4,3))]==[S.Rational(1001,1024),S.Rational(8415,64),S.Rational(33,4),S.Rational(44,81)]
A=17*d; B=-210*d*d; C=500*d**3
D=int(S.discriminant(X**3+A*X**2+B*X+C,X))
Pq=(F(40*d,7),F(10*d*d,49))
assert Pq[1]**2==Pq[0]**3+A*Pq[0]**2+B*Pq[0]+C
for p,target,order in ((19,(1,12),12),(23,(16,20),8)):
 assert D%p!=0
 mod=lambda q:q.numerator*pow(q.denominator,-1,p)%p
 Pt=tuple(map(mod,Pq));assert Pt==target
 def add(a,b):
  if a is None:return b
  if b is None:return a
  x,y=a;u,v=b
  if x==u and (y+v)%p==0:return None
  m=((v-y)*pow((u-x)%p,-1,p) if x!=u else (3*x*x+2*A*x+B)*pow(2*y%p,-1,p))%p
  z=(m*m-A-x-u)%p
  return z,(m*(x-z)-y)%p
 a=Pt
 for m in range(1,order):
  assert a is not None
  a=add(a,Pt)
 assert a is None
print("square-class separation, nontrivial trace extension, and nontorsion residue divisor checked exactly")
