import sympy as S
r,t,v=S.symbols("r t v", real=True);s=S.symbols("s",positive=True)
B=[]
for j,k in [(3,4),(4,3),(2,4),(2,3)]:
 J=j+k;P=S.Poly((1+t)**j*(1-t)**k,t);D=S.Integer(1)+r*r/4
 R=S.cancel(S.Rational(1,2**(J-1))*r**(2*J-8)*sum(P.nth(2*m)*D**(m-5)*sum(S.binomial(4-m,v)*(r*r/4)**v/S.Integer(2*m+2*v+1) for v in range(5-m)) for m in range(J//2+1)))
 ant=S.integrate(R,r,risch=True)
 assert S.cancel(S.diff(ant,r)-R)==0 and ant.subs(r,0)==0
 total=S.simplify(S.limit(ant,r,S.oo))
 b=S.beta(k+1,S.Rational(9,2)-k)*S.beta(j+k-S.Rational(7,2),S.Rational(9,2)-j)
 import math
 from fractions import Fraction as F
 def g(q):
  q=F(q)
  if q.denominator==1:return F(math.factorial(int(q)-1)),0
  n=int(q-F(1,2));return F(math.factorial(2*n),4**n*math.factorial(n)),1
 def bf(a,b):
  x,r=g(a);y,s=g(b);z,t=g(a+b);return x*y/z,r+s-t
 m,e=bf(F(k+1),F(9,2)-k);n,f=bf(F(J)-F(7,2),F(9,2)-j)
 assert e+f==2 and total==S.Rational(m*n)*S.pi
 print((j,k),S.factor(R),S.factor(ant),total)
