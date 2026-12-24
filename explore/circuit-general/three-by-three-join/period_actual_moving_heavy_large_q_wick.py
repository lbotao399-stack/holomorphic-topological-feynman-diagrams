from sympy import *
x,y,t=symbols('x y t')
m=Rational(1,2)+t*y+t*t*(x*x+y*y)
g=series(log((Rational(1,2)+t*y)/m)+log(1+(t*x/m)**2/3+(t*x/m)**4/5),t,0,5).removeO().expand()
print(collect(g,t))
g3=g.coeff(t,3);g4=g.coeff(t,4)
P=g4+g3*g3/2-2*y*g3/3+Rational(28,45)*x*x+Rational(8,9)*y*y+Rational(68,45)
def moment(k,v):return 0 if k%2 else factorial2(k-1)*v**(k//2)
print('expanded',expand(P));print('first correction',sum(c*moment(i,Rational(3,4))*moment(j,Rational(1,4)) for (i,j),c in Poly(P,x,y).terms()))
