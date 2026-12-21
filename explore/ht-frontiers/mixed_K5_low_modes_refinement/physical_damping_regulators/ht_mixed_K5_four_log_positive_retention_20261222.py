from fractions import Fraction as F
from math import comb
R=6
c=list(map(F,['-358907/536544','283675/89424','-211001/44712','1598009/715392']))
mom=lambda r:R**r*sum(x/(r+i) for i,x in enumerate(c))
assert tuple(mom(r) for r in range(4,8))==(-F(1,4),-F(21,160),-F(1,6),-F(143,1610))
b=[sum(c[i]*F(comb(k,i),comb(3,i)) for i in range(k+1)) for k in range(4)]
assert max(map(abs,b))<F(67,100)
assert b[0]<0<b[3]
print('four exact moments; |ψ|<.67, retained 1−ψ>.33, profile changes sign')
