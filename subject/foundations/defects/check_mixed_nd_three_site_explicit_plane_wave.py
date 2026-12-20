"""Replay the explicit mixed-N/D plane-wave arithmetic and heat derivative bounds."""
from fractions import Fraction
from decimal import Decimal, localcontext
from math import e
import sympy as s

w,f=s.symbols("w f")
P=(f+1)**2*(f-1)
K_left=s.integrate(P,(f,0,1))+s.Rational(1,4)
K_right=s.integrate(P,(f,0,-1))+s.Rational(1,4)
assert (K_left,K_right,K_right-K_left)==(-s.Rational(2,3),s.Rational(2,3),s.Rational(4,3))

# Bound v^j exp(-3v/4) using e> 8/3, thus without floating point.
# The degrees i+ell-relative are even for each nonzero monomial.
for start,relative in ((s.Integer(1),0),(w,1)):
    poly=start
    for ell in range(6):
        bound=Fraction(0)
        for (i,), coeff in s.Poly(poly,w).terms():
            assert (i+ell-relative)%2==0
            j=(i+ell-relative)//2
            assert j>=0
            bound+=abs(int(coeff))*((Fraction(j,2)**j) if j else 1)
        assert bound<=50**ell
        poly=s.diff(poly,w)-2*w*poly

# Scale-independent cutoff derivative budgets at the smallest used width.
x=s.symbols("x")
step=s.integrate(140*x**3*(1-x)**3,x)
assert step.subs(x,1)-step.subs(x,0)==1
for j,cap in enumerate((280,10**5,10**8),1):
    poly=s.Poly(s.diff(step,x,j),x)
    # Bernstein coefficients bound the supremum on the unit interval.
    n=poly.degree()
    bs=[sum(poly.nth(i)*s.binomial(k,i)/s.binomial(n,i) for i in range(k+1)) for k in range(n+1)]
    assert max(map(abs,bs))*8**j<=cap

assert 5+3+3+12+9+6+8+9==55
with localcontext() as ctx:
    ctx.prec=60
    D=Decimal
    pi_lo=D("3.14159265358979323846264338327950288419716939937510")
    pi_hi=pi_lo+D("1e-50")
    p_lo=pi_lo*(2*10**18+D(1)/2)
    p_hi=pi_hi*(2*10**18+D(1)/2)
    delta=D("1e-5")
    reg=128*delta/(2-delta)+D(10)**5/(p_lo*delta**2)
    one_site=pi_hi**D("1.5")/4*reg
    q=D(2)*D(10)**-1000
    M=D(10)**100
    shift=D(10)**60*((1+M.ln())/M+(1+p_hi)*M**2*q*(1-q.ln()))
    assert reg<D(".003") and one_site<D(".0042")
    assert shift<D("1e-36") and one_site+shift<D(".01")
    print("jump=4/3; Gaussian and cutoff derivative budgets exact")
    print("regular Fourier scalar error <",reg)
    print("one-site amplitude error <",one_site)
    print("two-site switch-on error <",shift)
