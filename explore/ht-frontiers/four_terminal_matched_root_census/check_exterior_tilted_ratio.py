from fractions import Fraction as F
from math import factorial
q=F(13,20);D=F(2,5)
a=lambda u:(35*u*u-60*u+24)/4
L=lambda u:(15*u*u-24*u+8)/4
assert (1+D*q)**2-4*D==-F(31,2500)
assert a(q)==-F(17,320) and a(9*q/10)>0
b=(1-q)*(6-7*q)
assert b==F(203,400) and b*F(9,10)*F(1,8)+a(q)==F(127,32000)
h=F(5,8)+F(3,8)*q*D+F(1,128)
assert a(q*h)>0
assert (4-5*q)/(1-q)==F(15,7)>2
h=F(5,8)+F(3,8)*q*D
assert L(q*h)==F(476347,51200000)>0
# Polynomial 2600x^3-2913x^2+187x+420 over four x-slabs in Bernstein form.
from math import comb
c=[F(420,800),F(187,800),-F(2913,800),F(2600,800)]
def slab(lo,hi):
 P=[sum(c[k]*comb(k,i)*lo**(k-i)*(hi-lo)**i for k in range(i,4)) for i in range(4)]
 return min(sum(P[i]*F(comb(j,i),comb(3,i)) for i in range(j+1)) for j in range(4))
assert [slab(F(j,4),F(j+1,4)) for j in range(4)]==[F(1041,2560),F(441,3200),F(71,38400),F(297,12800)]
h=F(5,8)+F(3,8)*F(7,40)
assert L(q*h)-F(1,24)==F(2023481,98304000)>0
ep=list(map(F,['2','9/4','11/4','13/4','15/4','17/4','9/2']))
exp_low=lambda x:sum(x**j/factorial(j) for j in range(11))
assert all(exp_low(lo)-1>6*hi/(5-hi) for lo,hi in zip(ep,ep[1:]))
assert exp_low(F(9,2))>81
assert 39**2-4*26*F(33,2)<0
print('PASS exterior tilted positive and negative Jensen margins')
