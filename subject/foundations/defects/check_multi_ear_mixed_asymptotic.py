import sympy as S
a,p,q,r,z=S.symbols("a p q r z",positive=True)
E=4*a+(a+1)*(p+q)+p*q
N=4*r*(a+1-r)+(a+1)*(p+q)+p*q
M=N+4*z*(a+1+q)
e=(a+1)*(1/p+1/q)+4*a/(p*q)
v=4*(1-r)*(r-a)/(p*q)
d=(a+1)/q
assert S.expand(E-p*q*(1+e))==0
assert S.expand(N-p*q*(1+e+v))==0
assert S.expand(M-N-p*q*(4*z/p)*(1+d))==0
pi=S.pi
tail=S.Rational(2,1)/pi*(pi/8)*S.Rational(3,4)
assert tail==S.Rational(3,16)
h_tail=tail*3*S.beta(S.Rational(1,2),2)
assert S.simplify(S.expand_func(h_tail))==S.Rational(3,4)
stable=lambda a:2*S.gamma(2*a)/S.gamma(a)
tilt=(3/(S.gamma(S.Rational(7,2))/S.gamma(3)))*stable(1)/stable(S.Rational(1,2))
assert S.simplify(tilt)==S.Rational(16,5)
assert S.simplify(S.expand_func(h_tail)*tilt/2)==S.Rational(6,5)
print("Exact Schur rescaling, core-tail constants, and weighted mixed correction checked.")
