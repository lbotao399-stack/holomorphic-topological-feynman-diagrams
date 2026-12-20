import sympy as s
pi=s.pi
assert s.gamma(s.Rational(3,2))==s.sqrt(pi)/2
assert s.gamma(s.Rational(7,2))/s.gamma(3)==15*s.sqrt(pi)/16
assert s.simplify(2*s.gamma(s.Rational(3,2))*s.gamma(s.Rational(7,2))/s.gamma(3)*(4/pi))==s.Rational(15,4)
assert 6*s.Rational(15,4)==s.Rational(45,2)
assert 10**293*67184640 < 10**304
assert (23+11)*10**293*67184640 < 23*10**305
print("Exact stable limiting constant and finite-compatible-source margins checked.")

