from fractions import Fraction as F
Z=10**12
C=F(209373309784,Z);A=F(4741226843,Z)
c=F(1001,10**6)+F(3,2000);p=F(10015,10**7)+F(1,1000)
# c = 1.001*0.001 + 1.5*0.001, p = 1.0015*0.001+0.001.
d=c*(2+c)+F(3,4)*((1+c)*p+c)
assert d<F(85,10000)
assert F(1000,999)**5/(1-d)**6<F(106,100)
E=F(6,100)*C+F(106,100)*A
assert (E*Z).__ceil__()==17588099041
L=F(47997041003-17588099041,Z);H=F(102928082943+17588099041,Z)
assert L>F(3,100)
assert (F(6,100)*C+F(106,100)*F(3,100))<F(47997041003,Z)
# Same source envelope on complex radius .005; use (1-4|w|)^-11 transport.
C_full=F(9506936726019,Z)
assert F(50,49)**11*(C_full+F(734,1000))<13
R=F(3,1000);radius=F(1,10**8)
assert F(1,1000)+radius+R<F(5,1000)
assert L-F(6500)*radius/R>F(87,10000)
print('PASS: signed nonreal target reset and true complex target neighborhood |w-i/1000|<=1e-8 at .0005<=|g|<=.001')
