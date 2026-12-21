from fractions import Fraction as F
assert F(32,31)**2-1 < F(1,15)
assert F(32,31)**4-1 < F(1,7)
assert F(32,31)**8 * F(7,6)**6 < 4
assert (F(1,15)+F(1,7))/(1-F(1,7)) < F(1,4)
C0 = 16*F(4,3)**13*F(5,3)**36
err = 2*C0*1184000000000*6*F(1,4)**50/F(3,4)**6
assert err < F(42,10**7)
