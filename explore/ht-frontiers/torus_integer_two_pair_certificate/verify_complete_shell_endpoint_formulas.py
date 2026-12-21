import sympy as s
B,d=s.symbols('B d'); A=B+d
NP=90*A**4+216*A**3*B+108*A*A*B*B+207*A*A-72*A*B**3+198*A*B-54*B**4-9*B*B+1676
assert s.cancel(NP.subs(B,(28-5*d*d)/(12*d))-(25*d**8+3622*d**6+229200*d**4+769888*d**2+614656)/(72*d**4))==0
import sympy as s
m,t=s.symbols('m t')
def distinct(x,y,X,Y,T):
 n,j=x+y,y; a=X+Y-T*n;b=Y-T*j;h=1-T*T
 F=15*j*a**3-(6*j+15*n)*a*a*b+(-9*j+6*n)*a*b*b+9*n*b**3+h*(a*(19*j**3-10*j*j*n-61*j*n*n+52*n**3)+b*(33*j*j*n-42*j*n*n+9*n**3))
 return -2*F/(27*x*x*(x*Y-y*X)*h)
b=1/(m*m+1-2*m*t);c=(m-t)*b
sh=2*((24*c-61)*b*b+(76*c*c-52*c)*b+52*c**3)/(27*b*(b-c*c))
U=s.factor(sh+distinct(m,1,1,0,t))
assert s.Poly(s.fraction(U)[0],t).degree()==3
assert s.factor(s.Poly(s.fraction(U)[0],t).nth(3))==-104*m*m*(m*m+3*m+1)
for e in [-1,1]:
 T=s.Rational(e,2)
 coeff=s.factor(U.subs(t,T)+distinct(m-e,1,m,1,s.Rational(1,2)))
 assert not s.Poly(s.fraction(coeff)[0],m).ground_roots()

