"""Tiny exact algebra only: known j=1,2,3 densities and first scaled correction."""
from math import factorial
import sympy as s

X,n,z,q,w=s.symbols("X n z q w")

def C(r,a):
    if r==0:return s.S.One
    return a*s.prod(a+r+i for i in range(1,r))/(4**r*factorial(r))

def h(m):
    return sum(s.rf(s.Rational(5,2),m-2*q)/factorial(m-2*q) for q in range(m//2+1))

def B(m,n):
    if m<0:return s.S.Zero
    return sum(C(r,n+s.S.Half)*h(m-2*r) for r in range(m//2+1))

def numerator(j,n):
    return s.expand((n+4*j+5)*B(2*j,n)-(2*j+1)*B(2*j+1,n)-(n+2*j+4)*B(2*j-1,n))

known=[
    (26+53*X-39*X**2)/50,
    (166+531*X-657*X**2+170*X**3)/700,
    (466+2069*X-3387*X**2+1601*X**3-245*X**4)/3360,
]
for j,g in enumerate(known,1):
    N=numerator(j,n)
    rho=sum(s.Rational(48,5)*factorial(2*j)*(-1)**(u-1)*N.subs(n,-u)*X**(u-1)/
            (factorial(u-1)*factorial(2*j+4-u)) for u in range(1,2*j+5))
    assert s.expand(rho-(1-X)**(j+2)*g)==0
    d=j+1
    for k in range(d+1):
        b=s.Rational(48,5)*factorial(2*j)*sum((-1)**v*s.binomial(k,v)*N.subs(n,-1-v)
             for v in range(k+1))/(s.binomial(d,k)*factorial(2*j+3-k)*factorial(k))
        gcoef=s.Poly(g,X)
        b0=sum(gcoef.nth(i)*s.binomial(k,i)/s.binomial(d,i) for i in range(k+1))
        assert s.cancel(b-b0)==0
    print("known density and both exact finite coefficient maps PASS j =",j)

chi=2/(1+s.sqrt(1-z*z))
assert s.series(s.log(chi),z,0,8).removeO()==z*z/4+3*z**4/32+5*z**6/96
amplitude=chi**s.S.Half*((1-z)**(-s.Rational(5,2))+(1+z)**(-s.Rational(5,2)))/(2*(1-z*z))
assert s.series(amplitude,z,0,4).removeO()==1+s.Rational(11,2)*z*z
lam=3*w/2
even=22*w+s.Rational(10,3)*w*w-(2*lam*lam+lam)
native=s.expand(even-9*w+s.Rational(4,3)*w*w-11*w)
beta=-s.Rational(7,2)*w+w*w/6
assert native==w/2+w*w/6
assert s.expand(native-beta)==4*w
print("Catalan log, even amplitude, and uniform moment first correction PASS")
