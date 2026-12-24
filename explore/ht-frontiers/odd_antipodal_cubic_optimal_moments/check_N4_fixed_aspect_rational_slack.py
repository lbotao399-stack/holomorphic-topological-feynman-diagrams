from fractions import Fraction as F
q=F(1, 2**900)
r=F(1, 2**90)
M=2**660
assert 4*M*q/r < F(1, 2**147)
assert 8*M*q/r**2 == F(1, 2**57)
assert 3*F(10**9, 2**37) < F(3, 100)
assert F(10**10, 2**37) < F(1,8)
B=2**96
assert F(9198945665951077045603766,B)*F(3,8)>F(1,2**17)
assert F(7,20) - F(24039944835748201604276748069,B) > F(1,25)
print("PASS exact rational slack for N4 fixed-aspect transfer")
