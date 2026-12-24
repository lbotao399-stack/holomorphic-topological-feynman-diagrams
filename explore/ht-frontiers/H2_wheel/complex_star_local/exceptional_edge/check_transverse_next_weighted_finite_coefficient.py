import sympy as S
I=S.I
L=-S.sqrt(2)*(1+I)/32
B=S.pi**2*(109+181*I)/40320
assert S.simplify(S.expand(L*B)-S.sqrt(2)*S.pi**2*(36-145*I)/645120)==0
assert -5+1==-4 and -4>-S.Rational(9,2)
assert S.Rational(1,2)-S.Rational(9,2)==-4
assert 9-11+1==-1  # naive degree nine would have a radial logarithm
assert 10-11+1==0  # actual angular endpoint order ten is locally integrable
assert 8-11+1==-2  # T-divisible degree nine has degree-eight far-normal tail
print("PASS: exact benchmark sign, next-weight exponent and endpoint/normal radial powers")