from fractions import Fraction as F
a=F(21,32)
mu=lambda r: -(a**(r-4))/r
assert mu(4)==-F(1,4) and mu(5)==-F(21,160)
assert -4*mu(4)*F(1,6)==F(1,6)
assert 5*mu(5)*F(4,675)==-F(7,1800)
print('signed non-omission window matches both first Abel logarithms exactly')
