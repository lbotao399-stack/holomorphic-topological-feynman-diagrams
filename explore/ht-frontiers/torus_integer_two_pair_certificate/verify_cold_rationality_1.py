import sympy as s
x,t=s.symbols('x t')
for d in [-1,1]:
 X=x+36;y=-(23*x+d)/36;Y=y-23
 P=x*X;S=x*x+X*X;B=x**4+X**4;C=S-2*P*t;W=x*y+X*Y-t*(x*Y+X*y);h=1-t*t;U=8*W+5*C;A=(x+y)*(x+2*y)-(X+Y)*(X+2*Y)
 F=3*d*S*U+4*d*P**2*h+52*P**2*A*t*h
 R=9*B*C*U+8*P**4*h**2
 H=s.Poly(s.resultant(s.fraction(s.factor(F))[0],s.fraction(s.factor(R))[0],t),x)
 assert H.degree()==39 and H.ground_roots()=={-36:8,-18:2,0:8,(-16 if d==-1 else -20):1}
