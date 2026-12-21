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
u=s/F(N)
M2=[F(),F()]
for j,(A,B,C) in enumerate([(1,0,0),(-2,6*s,-3*s*s),(1,-6*s,9*s*s)]):
    a=f(j*s)
    for i in range(N):
        x=j*s+i*u
        y=x+u
        b=f(y)
        w=A*(y**3-x**3)/3+B*(y*y-x*x)/2+C*u
        assert w>=0
        M2[0]+=w*b[0]
        M2[1]+=w*a[1]
        a=b
L=F(15,512)*(M0[0]-M1[1])
U=F(15,512)*min(M0[1],M0[1]-M1[0]+F(9,4)*M2[1])
Q=10**18
print(f"shift={s}, subdivisions/chamber={N}; residual B [{L.numerator*Q//L.denominator}, {-(-U.numerator*Q//U.denominator)}] / {Q}")
