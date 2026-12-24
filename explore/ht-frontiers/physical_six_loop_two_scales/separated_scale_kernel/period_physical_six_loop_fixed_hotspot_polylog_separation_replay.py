from fractions import Fraction as F
assert 1-F(15,32)**2+F(1,32)**2+F(9,160)<F(11,12)**2
assert F(11,12)*F(145,144)<F(15,16)
assert F(7,8)+F(23,8*288)+F(3,1024)<F(15,16)
rho=F(9,8)
assert 16*2**300*rho**(-1944)/(1-1/rho)**2 < F(1,10**6)
assert (3*19+6)*972**2==59521392
assert (3*45+6)*972**2==133214544
