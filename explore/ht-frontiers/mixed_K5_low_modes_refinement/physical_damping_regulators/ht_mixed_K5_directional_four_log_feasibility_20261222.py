from fractions import Fraction as F
lead=-F(11,48)
assert -F(4,675)-F(2,225)*lead==-F(7,1800)
high=F(203,7150)
assert -F(92,525525)+F(4,1715)*high==-F(2,18375)
assert F(1,45)*F(36,49)*F(1,4)*F(4,7)==F(4,1715)
print('exact RHS for the three independent angular moments')
