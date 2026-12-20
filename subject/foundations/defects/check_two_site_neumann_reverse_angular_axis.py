"""Exact spatial concentration mass and independent regular-moment check."""
import sympy as S
import numpy as np
from scipy.special import roots_laguerre,roots_chebyt
from numpy.polynomial.legendre import leggauss

I=S.gamma(S.Rational(3,2))**3*S.gamma(S.Rational(1,2))/S.gamma(S.Rational(7,2))
I*=S.Rational(4,7)
assert S.simplify(I-4*S.pi**S.Rational(3,2)/105)==0
print("Exact three-time delta-mass integral:",S.simplify(I),"; coefficient per kappa",S.simplify(-8*S.sqrt(S.pi)*I))

def regular(x,n,l0,l1,l2):
    H,wtH=roots_laguerre(n)
    r,wtR=roots_chebyt(n)
    r=(1+r)/2
    LL,R1,SS,R2=np.ix_(H,r,H,r)
    aa=LL*R1; Z=LL*(1-R1); B=SS*R2; G=SS*(1-R2)
    a=x*x/aa; b=1/B; Y=1/G
    kap=l0+l2/2
    out=0.
    for z in (x-1,x+1):
        d=z*z/Z
        X=a+d
        Delta=X*Y+b*(X+Y)
        Delta0=d*Y+b*(d+Y)
        ell1=(Y*(l1*a-kap*b)+b*l1*a)/Delta
        W1=Y/Delta*(l1-ell1)
        W2=-Y/Delta*ell1
        W0=kap*b*Y*Y/(Delta0*Delta0)
        F=2*(1-2*G)*(2*W1*np.sign(z)-(W2-W0)*(1-2*aa)*abs(z)/(x*Z))
        out+=np.einsum('i,j,k,l,ijkl->',wtH,wtR,wtH,wtR,F)
    return out
for triple in ((-1,2,3),(1,0,0)):
    l0,l1,l2=triple
    target=16*np.pi**2*(l1+l0+l2/2)/105
    nodes,weights=leggauss(40)
    val=0
    for x,y in ((0,1),(1,2),(2,6),(6,20),(20,50)):
        ts=(x+y)/2+(y-x)*nodes/2
        val+=(y-x)/2*sum(w*regular(t,22,*triple) for t,w in zip(ts,weights))
    val+=l1*np.pi**2/(8*50)
    print("Regular half-moment quadrature",triple,val,"target",target)
    assert abs(val-target)<.12
