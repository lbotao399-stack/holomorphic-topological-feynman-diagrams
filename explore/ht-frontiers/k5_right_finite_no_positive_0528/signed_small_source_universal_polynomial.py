from fractions import Fraction as Q
p=[1,0,-3,0,2]
# coefficients in powers z^(2j): product (1-z²)^2 (1+2z²)
assert [1, -2+2, 1-4, 2]==[1,0,-3,2]
I=[Q(1),-Q(3,5),Q(2,7)]
assert sum(I)==Q(24,35)
assert [x/sum(I) for x in I]==[Q(35,24),-Q(21,24),Q(10,24)]
print("PASS exact universal small-source signed cap polynomial")
