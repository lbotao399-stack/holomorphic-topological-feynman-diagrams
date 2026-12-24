import sympy as s
u,v,N,A,B,E=s.symbols('u v N A B E',real=True)
G=s.factor((18*A*A+84*A*B+18*B*B+24).subs(A,-3*B/5))
assert s.solve(G,B**2)==[s.Rational(25,27)]
for sign in [-1,1]:
    vr=(sign*s.Rational(5,3)-1)/2
    ur=s.Rational(-sign-1,2)
    assert ur in (-1,0) and s.denom(vr)==3
Se=s.symbols('S',real=True)
s2=28*Se*E/18;s3=1676*Se*E/432
assert s.factor((s3-s.Rational(15,8)*s2).subs(E,Se)-s.Rational(26,27)*Se**2)==0
x,y,C,r=s.symbols('x y C rho',real=True,nonzero=True)
Pa=C-4*r*r*x*x;Pb=C-4*r*r*y*y
assert s.cancel((x*x-y*y)/(Pa*Pb)-(1/Pa-1/Pb)/(4*r*r))==0
