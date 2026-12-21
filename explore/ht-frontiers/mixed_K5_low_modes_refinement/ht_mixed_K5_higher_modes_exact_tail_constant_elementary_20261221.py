"""Rational finite Fourier proof that the compact tail constant is elementary."""
from fractions import Fraction as F
from collections import defaultdict
from math import isqrt

def mul(x,y):
    z=defaultdict(F)
    for i,a in x.items():
        for j,b in y.items():
            z[i+j]+=a*b
    return z

def cos_coeff(n):
    # z=e^(2i theta): sin^2=(2-z-z^-1)/4 and cos^2=(2+z+z^-1)/4.
    s={0:F(1)}
    for _ in range(n):
        s=mul(s,{0:F(1,2),1:-F(1,4),-1:-F(1,4)})
    s=mul(s,{0:F(1,2),1:F(1,4),-1:F(1,4)})
    return [s[0]]+[2*s[k] for k in range(1,n+2)]

def sin_integral(k):
    return F(1-(-1)**abs(k),2*k) if k else F(0)

def pair(n,m):
    a,b=cos_coeff(n),cos_coeff(m)
    rat=sum(a[l]*b[0]*F((-1)**l-1,4*l*l) for l in range(1,len(a)))
    rat+=sum(a[l]*b[k]*F(1,4*k)*(sin_integral(k+l)+sin_integral(k-l))
             for k in range(1,len(b)) for l in range(len(a)))
    return rat,a[0]*b[0]/8 # coefficients of 1 and pi^2

p=(1,5,-5,-1)
T=[pair(3-j,j) for j in range(4)]
assert T==[(F(7,360), F(5,2048)),(F(1,360),F(1,1024)),
           (-F(1,360),F(1,1024)),(-F(7,360),F(5,2048))]
for j,row in enumerate(T):print('r exponent',6-2*j,'z exponent',2*j,'pair',row)
I=tuple(2*sum(p[j]*T[j][k] for j in range(4)) for k in range(2))
assert I==(F(2,15),F(0))
C=F(7,10)*I[0]
assert C==F(7,75)
print('exact compact integral',I[0],'; physical limiting C / sqrt(pi)=',C)

D=10**60
pi0=F('3.14159265358979323846264338327950288')
pi1=F('3.14159265358979323846264338327950289')
# Machin pi=16 atan(1/5)-4 atan(1/239), alternating rational sums.
def atan_bounds(v,n):
    a=sum((F((-1)**j,(2*j+1)*v**(2*j+1)) for j in range(n)),F(0))
    b=a+F((-1)**n,(2*n+1)*v**(2*n+1))
    return min(a,b),max(a,b)
x,y=atan_bounds(5,40),atan_bounds(239,40)
assert pi0<16*x[0]-4*y[1]<16*x[1]-4*y[0]<pi1
def rootfloor(P):return F(isqrt((P.numerator*D**2)//P.denominator),D)
lo=C*rootfloor(pi0); hi=C*(rootfloor(pi1)+F(1,D))
def disp(r,up):
    n=10**24*r.numerator
    k=-((-n)//r.denominator) if up else n//r.denominator
    return f'{k//10**24}.{k%10**24:024d}'
print('directed decimal:', disp(lo,0), disp(hi,1))
