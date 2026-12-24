from fractions import Fraction as F
from math import comb
import sys
R=[list(map(int,l.split())) for l in open(sys.argv[1])]
assert len(R)==718 and all(x[6]+x[7]==8 and x[0]+x[1]+x[3]+x[4]<=9 for x in R)
assert F(25,9)-2>0 and (F(25,9)-2)*(F(25,9)-1)-1>0
assert F(3,4)**2>F(1,2)
h=F(1,200); n=7
def mul(a,b):return [sum(a[j]*b[k-j] for j in range(k+1)) for k in range(n)]
S=[F(1),F(5,3)]+[F(3,4)**(j-1) for j in range(2,n)]
W=[F(comb(j+8,8)) for j in range(n)]
for i in range(8):W=mul(W,S)
M=(1+F(5,3)*h+F(3,4)*h*h/(1-F(3,4)*h))**8/(1-h)**9
def T(k):return M-sum(W[j]*h**j for j in range(k))
upper=F(60502888718,10**8)*T(3)
lower=F(341337491855970+591790034160389,10**8)*T(6)
mid=F(105297036+17149143383,10**12)
linear=F(100582749236449,10**12)*h
quad=F(1695772271728239,10**12)*h*h
G=linear+quad+upper+lower+mid
B=F(4737161,448000);C=F(9506936726019,10**12)
assert G<F(733964,10**6)
assert F(10000,9999)**11*(C+G)<F(999,1000)*B
H=F(39,10000); r=H/h
positive=linear*r+quad*r*r+(upper+mid)*r**3+lower*r**6
assert F(3526,100)**2+F(1449,10)**2>F(99,100)**2*F(20201,10000)*F(22321,2)
Y=(C+positive)/(1-H-2*H*H)**11
assert Y<F(99,100)*B
print('PASS: whole frozen negative budget <733964/10^6 and certified positive side up to 39/10000')
def exact_tail(t,k):
 a=(1+F(5,3)*t+F(3,4)*t*t/(1-F(3,4)*t))**8/(1-t)**9
 return a-sum(W[j]*t**j for j in range(k))
def ge(t):
 s=t/h
 return linear*s+quad*s*s + F(60502888718,10**8)*exact_tail(t,3)+F(933127526016359,10**8)*exact_tail(t,6)+mid*(s**3 if s<=1 else s**5)
t=F(6,1000)
neg=(C+ge(t))/(1-t*t)**11
assert F(999,1000)*B-neg>F(126,10000)
t=F(41,10000)
rat=2*((36-73*t-99*t**3)**2+145**2)/(F(22321)*(2+2*t+t*t))
assert rat>F(997,1000)**2
pos=(C+ge(t))/(1-t-2*t*t)**11
assert F(997,1000)*B-pos>F(293,10000)
print("PASS: complete coefficient noncancellation on [-.006,+.0041], strict exact sided margins")
