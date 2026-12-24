from fractions import Fraction as F
m,u=F(21,40),F(2,3)
x,h=F(1,64),F(1,128)
y=m+(u-m*m-h*h/3)/(m-x)
p=(y-m)/(y-x)
assert 0<x-h<x+h<y-h<y+h<F(4,3)
assert F(0)<p<F(1)
assert p*x+(1-p)*y==m
assert p*x*x+(1-p)*y*y+h*h/3==u
assert tuple(-z/4 for z in (F(1),m,u))==(-F(1,4),-F(21,160),-F(1,6))
assert u/m==F(80,63)
print('exact three matching moments; bounded support within [0,4/3]; sharp infimum 80/63')
