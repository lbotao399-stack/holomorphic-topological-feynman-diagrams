from fractions import Fraction as F
# Positive first moment from a compact box, crude rational bounds on its square root.
lower=F(1,8)*F(3,8)*F(3,6**5*3) # sqrt(6)<3
assert lower>F(1,10**6)
assert F(768,1000**4)<F(1,10**9)
assert lower/4>F(768,1000**4)
assert F(1,10000)*1000==F(1,10) and F(1,20000)*1000==F(1,20)
assert F(1,4)*2*(F(1,4)+F(1,6))/2==F(5,48)
# The t-integral of 2v e^-v is 2; half factors from hJ and E give above sign coefficient.
print("pure-wave strict moment sign and split-endpoint prefactor checked")

