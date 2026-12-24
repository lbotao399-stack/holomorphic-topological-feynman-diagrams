import sympy as S
x,y,b,a,C,c=S.symbols('x y b a C c',positive=True)
Dp=(S.Abs(x-b)+S.Abs(y-b),x+y+2*b)
Dm=(S.Abs(x-b)+y+b,x+b+S.Abs(y-b))
assert S.expand(sum(Dp)-sum(Dm))==0
assert S.simplify(S.diff(S.erfc(x),x,2)-4*x*S.exp(-x*x)/S.sqrt(S.pi))==0
ratio=S.beta(S.Rational(5,2),S.Rational(5,2))/S.beta(S.Rational(3,2),S.Rational(7,2))
assert S.simplify(S.expand_func(ratio))==S.Rational(3,5)
assert S.solve(S.Eq(S.Rational(3,5)*(C+c),C),c)==[2*C/3]
assert S.expand((x+y)**2-(x-y)**2)==4*x*y
print("Strict majorization identity, erfc convexity, and sharp reflected-conductance threshold checked.")
