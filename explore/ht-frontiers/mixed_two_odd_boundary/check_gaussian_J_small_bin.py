from fractions import Fraction as F
r=F(1,10000)
pi_hi=F(22,7)
assert F(1435,1024)*pi_hi<F(9,2)
assert F(121,80)*F(24,25)*F(19,10)*F(1,3)*F(15,64)>F(1,5)
assert -F(1,10)+F(9,2)*F(1,100)+28*r < -F(1,20)
assert F(201,10)<27
assert -F(1,20)*F(1,40)*F(2,3)*F(1,10**6)==-F(1,1200000000)
print("PASS: exact strict small-bin Gaussian slope constants")
