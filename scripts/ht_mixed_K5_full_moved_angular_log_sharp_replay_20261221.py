# Exact rational checks, no external packages.
from fractions import Fraction as Q
from math import factorial
N=6
def add(p,q):return [a+b for a,b in zip(p,q)]
def scale(p,a):return [a*x for x in p]
def mul(p,q):return [sum((p[j]*q[i-j] for j in range(i+1)),Q()) for i in range(N+1)]
def one():return [Q(1)]+[Q()] *N
def exp(a):return [Q(a)**j/factorial(j) for j in range(N+1)]
def powr(p,j):
    a=one()
    for _ in range(j):a=mul(p,a)
    return a
def moved(T,d):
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
for T,d in [(1,0),(2,1),(2,2),(7,2)]:
    z=moved(T,d)
    assert z[1:5]==[Q(T,2),-Q(d*d,8),Q(T*(2*T*T+3*d*d),96),-Q(5*d**4,768)]
    assert z[6]==-Q(23*d**6,368640)
for s in [Q(1),Q(6,5),Q(3),Q(20)]:
    A=(s+1/s)/2;x=(s-1/s)/2
    for u in [Q(0),Q(1,3),Q(7,8),Q(1)]:
        assert (A-x+x*u*u)**2-u*u*(1+x*x*u*u)==(A-x)**2*(1-u*u)
print("exact moved coefficients and boundary-square algebra verified")

