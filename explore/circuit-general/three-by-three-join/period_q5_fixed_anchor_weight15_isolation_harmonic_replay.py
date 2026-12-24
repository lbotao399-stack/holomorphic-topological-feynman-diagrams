from fractions import Fraction,Fraction as F
from period_ordinary_harmonic_reducer import add,reduce
W={'anchor':{(-1, 0, -1, 0, 6, 0, 2): Fraction(266048747677, 24858919800000), (-1, 0, 0, -1, 7, 0, 0): Fraction(12031832489, 9667357700000), (-1, 0, 0, -1, 6, 1, 1): Fraction(-12031832489, 1381051100000)},'moving':{(-1, 0, -1, 0, 6, 0, 2): Fraction(10564598294103938797, 1424453670344499200406000), (-1, 0, 0, -1, 7, 0, 0): Fraction(10564598294103938797, 9971175692411494402842000), (-1, 0, 0, -1, 6, 1, 1): Fraction(-10564598294103938797, 1424453670344499200406000)}}
A=(False,6,2,0); M=(True,7,0,0)
a=F(1564451,1572105600); m=F(-223493,2358158400)
T={k:add(*[(c,reduce(n,p,q,l==-1)) for (i,j,k2,l,n,p,q),c in V.items()]) for k,V in W.items()}
assert T=={'anchor':{A:a,M:m},'moving':{}}
U={'anchor':F(-1,26000),'moving':F(-80000,22250846541339)}
x=U['anchor']/U['moving']; assert x==F(1711603580103,160000000)
# Pre-established G7 W15 = 7 E7/8!, E7=2M7/21.
from math import factorial
g7=F(7,factorial(8))*F(2,21); assert g7==F(1,60480)
y=-m/g7; assert y==F(1564451,272935)
assert U['anchor']-x*U['moving']==0 and m+y*g7==0
print('G_anchor -',x,'G_moving +',y,'G7 leads with',a,'A6[I2]')
