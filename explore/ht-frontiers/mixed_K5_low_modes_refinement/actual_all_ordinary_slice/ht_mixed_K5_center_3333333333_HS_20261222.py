from fractions import Fraction as F
from math import isqrt
pi=F('3.141592653589794'); low=F('3.141592653589793'); D=10**32
def rt(x,up=False):
 return F(isqrt(x.numerator*D*D//x.denominator)+bool(up),D)
def bound(j):
 b=4*j*j-1
 return F(3,4)*rt(F(3),True)*pi*rt(pi,True)/(j*b*rt(F(b)))
K=8;a=K+F(1,2);x=F(4,K+1);C=3*pi*pi*rt(pi,True)/224
B=((1+6*x*x+x**4)/(1-x*x)**4-1)/(x*x)
total=sum(bound(j) for j in range(1,K+1))+C/a**4+F(32,3)*C*B/a**6
assert total<F('1.47257') and total*16/(3*rt(low))<F('4.431')
print('center whole J/4 <1.47257, original I <4.431')
