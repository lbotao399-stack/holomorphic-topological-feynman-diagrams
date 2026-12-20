import sympy as s
a=s.symbols('a')
Aq=(-s.Rational(803,7560),s.Rational(35,72),s.Rational(307,72),-s.Rational(13829,1080))
Bq=(s.Rational(79,5760),-s.Rational(7,128),-s.Rational(499,1152),s.Rational(7483,5760))
Ap=(-s.Rational(9833,151200),s.Rational(2527,720),-s.Rational(479,96),-s.Rational(2843,5400))
Bp=(s.Rational(7,512),-s.Rational(35,96),s.Rational(785,1536),s.Rational(599,11520))
for t in [Aq,Bq,Ap,Bp]:
 J=s.factor(sum(v/(2*a+2*j+1) for j,v in enumerate(t)))
 print(J, s.Poly(J.as_numer_denom()[0],a).all_coeffs())

r=[s.factor(sum(v/(2*a+2*j+1) for j,v in enumerate(t))) for t in [Aq,Bq,Ap,Bp]]
v=s.factor(r[0]*r[3]-r[1]*r[2])
print('RATIONAL_DETERMINANT',v)
print('NUMERATOR COEFF',s.Poly(v.as_numer_denom()[0],a).all_coeffs())
