from fractions import Fraction as Q
B=Q(2)/(Q(5,2)*Q(7,2)*Q(9,2))
assert B==Q(16,315)
a,b,c=Q(3),Q(1,2),Q(2)
assert (a/(a+b+c),b/(a+b+c),c/(a+b+c))==(Q(6,11),Q(1,11),Q(4,11))
assert 1/(3*B)==Q(105,16)
assert (Q(4,35)/B,Q(2,5)/B)==(Q(9,4),Q(63,8))
assert Q(3,128)/B==Q(945,2048) # first inverse-v moment multiplies pi
assert (a-1)/(a+b+c-2)==Q(4,7)
assert Q(5)/(Q(5)+3)==Q(5,8)
print("PASS exact positive-lobe probability constants")
