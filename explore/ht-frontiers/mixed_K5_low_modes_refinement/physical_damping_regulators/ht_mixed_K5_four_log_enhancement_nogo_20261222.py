from fractions import Fraction as F
r=lambda l:F(l*l-4,2*l+1)
d2=r(4)*r(5); d3=d2*r(6)
assert (d2,d3)==(F(28,11),F(896,143))
ball=(6*d2-d3)/210
assert ball==F(644,15015)
b=F(9,49)*ball/45
assert b==F(92,525525)
mu=-F(2,18375)/(7*b)
assert mu==-F(143,1610)
assert -4*mu==F(286,805)<F(2,3)**2/F(21,40)==F(160,189)
print('fourth physical log forces impossible nonnegative third moment')
