from fractions import Fraction as F
from math import factorial
A,B=F(127,64),F(7,8)
moment=lambda a,t:F(factorial(a))/A**(a+1)*F(factorial(t+3),6)/B**(t+4)
terms=[(F(7),0,3),(F(1),1,2),(F(1,128),0,4),(F(1,384),0,5)]
constant=F(8,15)*sum(c*(2*moment(a+1,t)+moment(a,t+1)) for c,a,t in terms)
assert constant<F(5462)
assert F(6,35)-F(5462,31862)>0
print('exact remainder constant upper',float(constant),'strict positivity for j>=31862')
