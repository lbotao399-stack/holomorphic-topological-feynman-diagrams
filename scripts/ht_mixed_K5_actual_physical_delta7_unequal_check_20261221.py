from fractions import Fraction as Q
Y,U=-Q(409,196),-Q(121,196)
cb=[Q(2,96)+Q(2,60)+Y/20, Q(3,96)+Q(1,36)+Y/24,
    Q(3,96)+Q(1,36)+U/24, Q(2,96)+Q(2,60)+U/20]
assert [35280*x for x in cb]==[-1770,-985,1175,822]
assert sum(cb)==-Q(379,17640)
def P(r):return 822+1175*r-985*r*r-1770*r*r*r
assert P(Q(85506118535,10**11))>0>P(Q(85506118536,10**11))
print("exact polynomial, equal-radius check and root bracket pass")

