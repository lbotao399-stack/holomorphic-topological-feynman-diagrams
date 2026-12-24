import sympy as s
t=s.symbols('t')
def eliminant(x,X,d):
 P=x*X;S=x*x+X*X;E=x*x-X*X;B4=x**4+X**4;h=1-t*t;C=S-2*t*P
 A=9*B4*C*C;B=-8*P**4*h*h
 return s.cancel(-13*t*E*(3*A*A-2*A*B-B*B)-832*t*E*h*A*A/(C*C)+d*(16*(15-13*h*S/C)*A*A+8*B*A*(3*S*C/(P*P*h)+26*t*(t*S-2*P)/C)))
x,X=s.symbols('x X')
J=eliminant(x,X,1)
assert s.Poly(J,x,X,t).domain.is_ZZ
assert s.Poly(J,t).degree()==9
assert s.factor(s.Poly(J,t).LC()-832*(x*x-X*X)*(x*X)**8)==0
assert s.cancel(eliminant(x,-X,-1).subs(t,-t)+J)==0
q=s.Poly(eliminant(s.Integer(49),s.Integer(2),s.Integer(1)),t).primitive()[1]
qm=s.Poly(q,t,modulus=61).monic()
assert qm.as_expr()==t**9-18*t**7-20*t**6+3*t**5+5*t**4+14*t**3+19*t*t-7*t+17
def modpow(a,e,b):
 r=s.Poly(1,t,modulus=61)
 while e:
  if e&1:r=(r*a).rem(b)
  a=(a*a).rem(b);e//=2
 return r
z=s.Poly(t,t,modulus=61);w=z
for k in range(1,10):
 w=modpow(w,61,qm)
 if k==3:assert s.gcd(qm,w-z).degree()==0
assert w==z
print('degree-preserving irreducible F_61 specialization verified')
