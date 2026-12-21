from math import isqrt
from fractions import Fraction as F
from sys import argv

Q=10**45
pi=F("3.141592653589793")
root=F(isqrt(pi.numerator*Q**2//pi.denominator),Q)
assert root**2<=pi
baseline=[
".0007185955056620092",".0000000001701480647991",
".0000000018340433941262",".0000000000015203631854",
".000008827738088640726",".0000007285477286824574",
".00000011991151822793144","1.0070085438959970e-8","2.1319057189047225e-9",
"5.207458884766142e-10","1.4137313781879043e-10",
]
if len(argv)>1:
 baseline=[argv[1]]+baseline[4:]
new=["4.156947704960827e-11","1.3010745208054104e-11","4.265948158763825e-12","1.4598326632011681e-12"]
base=4*root*(1+pi*pi/6)
scale=256*pi*root
floor=lambda x:(x.numerator*10**14)//x.denominator
c1=base+scale*sum(map(F,baseline))
c2=c1+scale*sum(map(F,new))
print("previous scaled 1e14",floor(c1))
print("new scaled 1e14",floor(c2))
print("disjoint-gain floor 1e14",floor(c2-c1))
