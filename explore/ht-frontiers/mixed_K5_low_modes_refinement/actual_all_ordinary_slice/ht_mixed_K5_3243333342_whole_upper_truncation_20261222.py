from fractions import Fraction as F
from math import isqrt
pi=F("3.141592653589794")
D=10**32
def rt(x,up=False):
    y=isqrt(x.numerator*D*D//x.denominator)
    return F(y+bool(up),D)
sqrt_pi=rt(pi,True)
C=3*pi*pi*sqrt_pi/224
def tail(K):
    a=K+F(1,2)
    x=F(4,K+1)
    B=((1+6*x*x+x**4)/(1-x*x)**4-1)/(x*x)
    return C/a**4+F(32,3)*C*B/a**6
def mode(k):
    a,b=k+F(5,6),k+F(2,3)
    return F(3,4)*rt(F(3),True)*pi*sqrt_pi / ((k+1)*(4*a*a-1)*rt(4*b*b-1))
total=sum(mode(k) for k in range(8))+tail(8)
scale=4*pi*sqrt_pi/3
assert total<F('4.728') and total*scale<F('35.102')
assert tail(8)<F('.000192') and tail(8)*scale<F('.001426')
assert tail(12)<F('.000019') and tail(12)*scale<F('.000142')
print('full J/4 <4.728 and original I <35.102; K=8/12 directed physical cutoffs pass')
