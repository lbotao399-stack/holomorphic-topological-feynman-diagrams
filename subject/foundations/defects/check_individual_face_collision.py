"""Cold direct quadrature on one continued lower edge face."""
from itertools import product
import mpmath as mp

mp.mp.dps = 50
L = mp.mpf(3)
err = mp.mpf(0)
for eta, side, scale, delta in product((-1, 1),(-1, 1), (mp.mpf(0), mp.mpf("0.3"), mp.mpf(3)), (-2,-4,-8)):
    eps = mp.mpf(10)**delta
    d = side*scale*mp.sqrt(eps)
    A, B = 1+d/2, 1-d/2

    # Literal Gaussian over one integrated real coordinate. For image
    # signs a,b, the two edge residuals are A-a*u and u-b*B.
    # The leftover covariance-free row on t1=eps uses the second edge
    # mean and its orientation; exterior parity supplies a. Integrate
    # over the whole line with factor 1/2 for the folded four patterns.
    def component(a,b):
        def integrand(l):
            s = mp.exp(l)
            t = eps+s
            g = 1/eps+1/s
            mean = (a*A/eps+b*B/s)/g
            normal = a*(mean-b*B)/s
            energy = (A-a*mean)**2/eps+(mean-b*B)**2/s
            return normal*mp.exp(-energy)*s/mp.sqrt(t)
        return mp.quad(integrand,[mp.log(eps),0,mp.log(L)])
    raw = mp.fsum((eta if a*b < 0 else 1)*component(a,b)
                  for a,b in product((-1,1),repeat=2))/2

    def formula(D):
        return mp.sqrt(mp.pi)*(mp.erf(D/mp.sqrt(2*eps))-mp.erf(D/mp.sqrt(L+eps)))
    expected = formula(d)+eta*formula(2)
    E = abs(raw-expected)
    err = max(err,E)
    assert E < mp.mpf("1e-40"), (eta,d,eps,E)

    # Rigorous analytical error (verified numerically on the same cases):
    # |erf(u)-erf(v)| <= 2/sqrt(pi)|u-v|.
    collar = mp.sqrt(mp.pi)*mp.erf(side*scale/mp.sqrt(2)) + eta*mp.sqrt(mp.pi)*mp.erfc(2/mp.sqrt(L))
    bound = 2*scale*mp.sqrt(eps)/mp.sqrt(L) + 2*eps/L**mp.mpf("1.5") + mp.sqrt(mp.pi)*mp.erfc(2/mp.sqrt(2*eps))
    assert abs(raw-collar) <= bound
print("36 literal signed Gaussian face integrals: max error",mp.nstr(err,8))
