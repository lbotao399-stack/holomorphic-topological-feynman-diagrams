"""Frozen directed small-cell erfc-Taylor pilot; no quadrature."""
from fractions import Fraction as F
from functools import lru_cache
from math import factorial as f, comb
S=1<<384
def iv(a,b=None):
    a=F(a); b=a if b is None else F(b)
    return (a.numerator*S//a.denominator,-((-b.numerator*S)//b.denominator))
def add(a,b):return (a[0]+b[0],a[1]+b[1])
def sub(a,b):return (a[0]-b[1],a[1]-b[0])
def mul(a,b):
    v=[i*j for i in a for j in b]
    return min(v)//S,-(-max(v)//S)
Z=iv(0); I=iv(1)
@lru_cache(maxsize=None)
def density(j):
    d=j+1; N=2*j+3; A=[1]
    for r in range(d):
        a,rem=divmod((3*r+d+8)*A[r]-(2*r+2*d+6)*(A[r-1] if r else 0),r+1)
        assert rem==0;A.append(a)
    def a(r):return A[r] if r>=0 else 0
    def b(r):return a(r)-2*a(r-1)
    raw=[F(0)]*(N+1)
    for k in range(d+1):
        r=d-k; gamma=F(k*(a(r)+b(r))+a(r-1)+2*b(r-1),2*4**j*f(k))
        assert gamma>0
        def w(p,l):
            if l==0:return F(1)
            u=p
            for i in range(1,l):u*=p+l+i
            return F(u,4**l*f(l))
        def v(p):
            return sum(w(p,l)*((F(p)+F(1,2))*F(f(2*(j-l)+3),6*4**(j-l)*f(j-l)*f(j-l+1))+(j-l+1)) for l in range(j+1))
        assert gamma==sum((-1)**i*comb(k,i)*v(-i) for i in range(k+1))/f(k)
        c=F(48,5)*f(2*j)*gamma/f(N-k)
        for h in range(N-k+1):raw[k+h]+=c*comb(N-k,h)*(-1)**h
    return [F(0)]+[x/(i+1) for i,x in enumerate(raw)]
def poly(raw,x):
    t=F(0)
    for a in raw[::-1]:t=t*x+a
    return t
