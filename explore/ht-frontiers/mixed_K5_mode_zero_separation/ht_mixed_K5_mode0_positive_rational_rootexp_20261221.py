from fractions import Fraction as Q
from math import factorial
def es(x,k):
    return sum(x**i/factorial(i) for i in range(k+1))
q=Q(7,4); ml,mr=40,28
hl=Q(14,25); pi=Q('3.14')
assert es(hl,6)>q and pi*pi/hl>Q(35,2)
assert es(Q(3),8)>20 and es(Q(5,2),7)>12
D=Q(4,12*20**5-1)
assert 196*(3*Q(22,7)/4)*Q(14,9)<720
low=(2/pi)*q**(-ml)
high=(2/pi)*q**(-mr)
width=(3*D+720*low+Q(3,2)*high)/(1-D)
assert width<Q('.00000055')
z=width*10**16
print('nodes',ml+mr+1,'directed width numerator at 1e16',
      -((-z.numerator)//z.denominator))
