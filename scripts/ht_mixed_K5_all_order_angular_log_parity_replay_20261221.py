from fractions import Fraction as Q
from math import factorial
N=9
def add(p,q):return [a+b for a,b in zip(p,q)]
def scale(p,a):return [a*x for x in p]
def mul(p,q):return [sum((p[j]*q[i-j] for j in range(i+1)),Q()) for i in range(N+1)]
def one():return [Q(1)]+[Q()] *N
def exp(a):return [Q(a)**j/factorial(j) for j in range(N+1)]
def powr(p,j):
    a=one()
    for _ in range(j):a=mul(p,a)
    return a
def coeff(T,d):
    a=add(one(),scale(exp(-2*d),-1))
    b=add(one(),scale(exp(-T-d),-1))
    z=[Q()]*(N+1); p=Q(1)
    for n in range(1,N+1):
        f=[Q()]*(N+1); c=Q(1)
        for j in range(n+1):
            f=add(f,scale(mul(powr(a,j),powr(b,n-j)),(-1)**j*c))
            c*=Q(1-2*j,2*(j+1))
        z=add(z,scale(f,p/2))
        p*=Q(2*n+1,2*n)
    return mul(z,exp(-T-Q(d,2)))
r=coeff(12,1)
assert [r[i] for i in (2,4)]==[-Q(1,8),-Q(5,768)]
assert r[3]==Q(12*(2*12**2+3),96)
for d in [0,1,2,3]:
    v=coeff(3,d)
    w=coeff(10,d)
    assert v[2::2]==w[2::2]
print("first coefficients and all even independence through degree eight:",r[2::2])

