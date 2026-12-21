
from fractions import Fraction as F
from math import prod
h=F(1,2000000)
N=F(1360,10**18)
B=F(328,10**9)
E=h*h/(1-h)**88*(5700*(1+h)**74+13376*(1+h)**75/(1-h)+8662*(1+h)**76/(1-h)**2)
loss=B*E/2
box=[F(3),F(20),F(1,17),F(1,16),F(23),F(14),F(5),F(7),F(1,4),F(1,2)]
volume=(2*h)**10*prod(box)
assert loss < N
assert volume*(N-loss)>F(68,10**75)
print('loss',float(loss),'box volume',float(volume),'mass lower negative magnitude',float(volume*(N-loss)))

