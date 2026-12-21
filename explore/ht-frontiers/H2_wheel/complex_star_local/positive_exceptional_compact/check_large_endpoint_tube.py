import sympy as S
e,s,u,v=S.symbols('epsilon s u v',real=True)
I=S.I;q=(-1+I)/S.sqrt(2);Z=u+I*v;w=e*q*Z
x=s+2*S.re(w);y=s+S.re(w)-S.im(w)
b=(e*q-I)/(1+I)
U=lambda X,Y,Z:I*b*X*Y+I*X*Z+b*Y*Z
a=S.Poly(S.expand(U(x,y,s)),e)
d=S.Poly(S.expand(U(1-x,1-y,1-s)),e)
assert S.simplify(a.nth(0))==0 and S.simplify(d.nth(0))==0
assert S.simplify(a.nth(1)-s*q*(s+Z))==0
assert S.simplify(d.nth(1)-(1-s)*q*(1-s-Z))==0
assert S.Abs(S.im(q))==1/S.sqrt(2)
print("PASS: both expanded chart stars and the cut-line separation")
