"""Three-link radial convolution by exact Mellin and Gegenbauer coefficients.

X is z, Y its conjugate and L = log(XY). See spectrum.md for normalization.
"""
from collections import Counter
from functools import lru_cache
from math import comb, factorial

from flint import fmpq as Q, fmpq_mpoly_ctx

C = fmpq_mpoly_ctx.get(('x', 'y', 'L'))
X, Y, L = C.gens()
W = X-Y
A = X*Y
B = (1-X)*(1-Y)


def swap(p):
    return p.compose(Y, X, L)


def spec(q, a, b, c, d, e):
    """Path powers a,b,c from unit point to z, radial powers d,e at its two vertices."""
    if not all(1 <= k < q for k in (a, b, c, d, e)):
        raise ValueError('The five position-space powers must lie between 1 and q-1.')
    h1 = q-a
    h2 = h1-d+q-b
    h3 = h2-e+q-c
    poles = [*range(1, h1+1), *range(h1-d+1, h2+1), *range(h2-e+1, h3+1)]
    return tuple(sorted(poles)), h3


@lru_cache(None)
def pf(H):
    """Partial fractions of 1/prod(u-h) for a multiset of three integer intervals."""
    count = Counter(H)
    coeff = {}
    for p, m in count.items():
        u = Q(1)
        t = r = Q(0)
        for v, n in count.items():
            if p != v:
                u /= (p-v)**n
                t -= Q(n, p-v)
                r += Q(n, (p-v)**2)
        if m > 3:
            raise ArithmeticError('A pole has multiplicity greater than the path length.')
        coeff[p, m] = u
        if m >= 2:
            coeff[p, m-1] = u*t
        if m >= 3:
            coeff[p, m-2] = u*(r+t*t)/2
    return {k:v for k,v in coeff.items() if v}


@lru_cache(maxsize=2048)
def residues(H, s):
    """Pair the two partial fractions and take every pole on the left."""
    terms = Counter()
    for (p, i), cp in pf(H).items():
        for (r, j), cr in pf(H).items():
            scalar = cp*cr*(-1)**(len(H)+j)
            for d in range(i):
                n = i+j-1-d
                terms[s-r, s-p, d, n] += scalar*Q((-1)**d*comb(n-1, j-1), factorial(d))
    return {k:v for k,v in terms.items() if v}


@lru_cache(None)
def eulerian(n):
    """Numerator of Li_{-n}(X) over (1-X)^(n+1)."""
    if n == 0:
        return X
    p = eulerian(n-1)
    return X*((1-X)*p.derivative(0) + n*p)


@lru_cache(None)
def angular(q, h, n):
    """Holomorphic half of the angular sum with denominator (N-h)^n."""
    lam = q-1
    out = [C.constant(0) for _ in range(6)]
    for k in range(lam):
        # Taylor coefficients at h of (lam-1)! N binom(N-k-1,lam-k-1).
        coeff = [factorial(lam-1)//factorial(lam-k-1)]
        for j in [0, *range(k+1, lam)]:
            coeff = [a*(h-j)+b for a,b in zip(coeff+[0], [0]+coeff)]
        power = (-1)**k*comb(lam+k-1, k)*Y**k*W**(lam-1-k)
        for d, c in enumerate(coeff):
            if c and n-d > 0:
                out[n-d] += power*c
            elif c:
                u = d-n
                if u >= lam:
                    raise ArithmeticError('Unexpected negative polylogarithm order.')
                out[0] += power*c*eulerian(u)*(1-X)**(lam-1-u)*(1-Y)**lam
    return out


def spectral(q, H, s):
    """Return coefficients of 1, S1,...,S5 with S_n = -P_{1 followed by n-1 zeros}.

    The common denominator is A^(q-2) W^(2q-3). Coefficient zero has an
    additional B^(q-1). Each path edge of power b supplies Gamma(q-b)/Gamma(b)
    separately. The angular factor Gamma(q-1) is included here.
    """
    lam = q-1
    if not H or max(H)-min(H) >= lam or s not in H:
        raise ValueError('No common Mellin strip for this path.')
    out = [C.constant(0) for _ in range(6)]
    for (r, t, d, n), v in residues(H, s).items():
        factor = v*X**(r+lam-1)*Y**(t+lam-1)*L**d
        for i, c in enumerate(angular(q, r-t, n)):
            if c:
                out[i] += factor*c
    out[0] -= swap(out[0])
    # Check every antiholomorphic coefficient, including all logarithmic terms.
    for i in range(1, 6):
        expected = (-1)**(i-1)*sum(out[j]*L**(j-i)*Q(1, factorial(j-i)) for j in range(i, 6))
        if swap(out[i])+expected:
            raise ArithmeticError('The two polylogarithm halves do not give the stated single-valued sum.')
    return out
