import sympy as s
alpha=s.symbols("alpha",positive=True)
radial_schwinger=s.pi**s.Rational(3,2)/(s.gamma(s.Rational(5,2))*s.gamma(s.Rational(3,2)))*s.gamma(s.Rational(3,2))*s.integrate(1,(alpha,0,1))
assert s.simplify(radial_schwinger)==4*s.pi/3
angular=s.Rational(1,3)-s.Rational(1,5)
scalar=(-4*s.pi)**3*radial_schwinger*angular
orientation=(-1)**7*(-s.pi**s.Rational(3,2))*(-2*s.I)**5*(s.pi/8)**4
assert s.simplify(scalar*orientation)==4*s.I*s.pi**s.Rational(19,2)/45
print("direct selected-edge normalized quartic sample:",s.simplify(scalar*orientation/(s.I*s.pi**s.Rational(19,2))))
