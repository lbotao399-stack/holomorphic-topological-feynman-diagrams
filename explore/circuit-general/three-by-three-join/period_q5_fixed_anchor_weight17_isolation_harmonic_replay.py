from fractions import Fraction,Fraction as F
from period_ordinary_harmonic_reducer import add,reduce
T={(-1, 0, 0, -1, 8, 0, 0): Fraction(-9461477428261, 11944902874760856000), (-1, 0, 0, -1, 7, 1, 1): Fraction(9461477428261, 1493112859345107000), (-1, 0, -1, 0, 8, 0, 0): Fraction(9461477428261, 17917354312141284000), (-1, 0, -1, 0, 6, 1, 3): Fraction(9461477428261, 639905511147903000), (-1, 0, -1, 0, 6, 2, 2): Fraction(-9461477428261, 639905511147903000)}
V=add(*[(c,reduce(n,p,q,l==-1)) for (i,j,k,l,n,p,q),c in T.items()])
Q=add((1,reduce(6,1,3,False)),(-1,reduce(6,2,2,False)))
B=F(9461477428261,639905511147903000); A=B/28
assert V==add((A,reduce(8,0,0,False)),(B,Q))
x=A*40320; assert x==F(37845909713044,1777515308744175)
assert add((1,V),(-x/F(40320),reduce(8,0,0,False)))==add((B,Q))
print('G9 -',x,'G8 leading W17',B,'A6[XY^3-X^2Y^2]')
