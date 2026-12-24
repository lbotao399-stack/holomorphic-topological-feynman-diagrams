from fractions import Fraction as F
from math import isqrt
from sys import argv

K=int(argv[1]) if len(argv)>1 else 6
N=int(argv[2]) if len(argv)>2 else 2048
s=F(1,2**K)
assert N>=2 and N%2==0
grid=10**22
def f(z):
    D=(1+z)**2-1
    a=isqrt(D.numerator*grid*grid//D.denominator)
    return 1+z-F(a+1,grid), 1+z-F(a,grid)
def add(terms,m):
    u=s/F(N)
    L=U=F()
    for j,(C,D) in enumerate(terms):
        a=f(j*s)
        for i in range(N):
            x=j*s+i*u
            b=f(x+u)
            # Linear chamber weights fixed sign after partition; root at 1.5*s aligns.
            w=(C*(x+u/2)+D)*u if m else C*u
            if w>=0: L+=w*b[0]; U+=w*a[1]
            else: L+=w*a[1]; U+=w*b[0]
            a=b
    return L,U
M0=add([(1,0),(-2,0),(1,0)],0)
M1=add([(1,0),(-2,3*s),(1,-3*s)],1)
assert M0[0]>0 and M1[0]>0
L=F(15,512)*M0[0]-F(15,512)*M1[1]
U=F(15,512)*M0[1]
Q=10**18
print(f"shift={s}, subdivisions/chamber={N}; residual B [{L.numerator*Q//L.denominator}, {-(-U.numerator*Q//U.denominator)}] / {Q}")
