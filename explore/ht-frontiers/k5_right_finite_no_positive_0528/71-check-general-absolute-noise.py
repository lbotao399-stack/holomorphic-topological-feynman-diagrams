import sympy as S
a,u,v,w,t,p,q,z=S.symbols('a u v w t p q z')
n=S.Rational(5,2)
I=lambda j:sum((-1)**k*S.binomial(j,k)*w**k/(n+k) for k in range(j+1))
row=[w*I(2),(1-w)**3,w*I(3)]
W=S.Matrix([[r.subs(w,1-x) for r in row] for x in (a,u,v)]).det()
P=S.Poly(S.cancel(-3465*W/((u-a)*(v-a)*(v-u))),a,u,v)
assert len(P.terms())==10
assert all(c>0 and all(0<=k<=2 for k in powers) and powers[1]+powers[2]>=2 for powers,c in P.terms())
f=lambda x:3-6*x+4*x*x
assert S.expand(f(p)*f(q)-16*p*p*q*q-(9-18*(p+q)+12*(p+q)**2+12*p*q*(1-2*(p+q))))==0
assert S.expand(9-18*t+12*t*t+3*t*t*(1-2*t)-(1-t)*(6*t*t-9*t+9))==0
assert S.expand(f(p)-(4*(p-S.Rational(3,4))**2+S.Rational(3,4)))==0
y=z*z-S.Rational(6,7)*z+S.Rational(1,7)
assert S.expand(z*(1-z)*S.diff(y,z,2)+(2-5*z)*S.diff(y,z)+12*y)==0
assert sorted(S.solve(y,z),key=float)==[(3-S.sqrt(2))/7,(3+S.sqrt(2))/7]
assert P.eval({a:1,u:1,v:1})>0
print("PASS general positive design polynomial, covariance guard, and near-merge optimum")
