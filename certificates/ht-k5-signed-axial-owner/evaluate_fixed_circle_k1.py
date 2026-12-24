"""Deterministic directed zero mode for the fixed K5 circle.

DO NOT RUN until authorized. All Fourier coefficients are exact Gaussian
integers after the common scaling below. Printed interval omits only a
declared common positive factor, and has no whole-Haar/global implication.
"""
from fractions import Fraction as F
from math import comb, factorial, isqrt, lcm
from argparse import ArgumentParser


def q(x):
    return x if isinstance(x, F) else F(x)


def gadd(a, b):
    return (a[0] + b[0], a[1] + b[1])


def gscale(a, n):
    return (a[0] * n, a[1] * n)


def gmul(a, b):
    return (a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0])


def gc(a):
    return (a[0], -a[1])


def poly_mul_linear(P, t):
    """Multiply by (1-t y), retaining exact Gaussian integer coefficients."""
    out = [(0, 0)] * (len(P) + 1)
    for i, p in enumerate(P):
        out[i] = gadd(out[i], p)
        out[i + 1] = gadd(out[i + 1], gscale(gmul(p, t), -1))
    return out


def floorf(a):
    return a.numerator // a.denominator


def ceilf(a):
    return -floorf(-a)


class Real:
    """Closed directed rational dyadic intervals; no floating point."""
    def __init__(self, bits):
        self.unit = 1 << bits

    def rd(self, a, b):
        z = self.unit
        return (F(floorf(q(a) * z), z), F(ceilf(q(b) * z), z))

    def ex(self, a):
        return self.rd(a, a)

    def plus(self, A, B):
        return (A[0] + B[0], A[1] + B[1])

    def minus(self, A, B):
        return (A[0] - B[1], A[1] - B[0])

    def mul(self, A, B):
        p = [a * b for a in A for b in B]
        return self.rd(min(p), max(p))

    def rat(self, A, b):
        b = q(b)
        return self.rd(min(A[0] * b, A[1] * b), max(A[0] * b, A[1] * b))

    def rec(self, A):
        assert A[0] > 0
        return self.rd(1 / A[1], 1 / A[0])

    def pow(self, A, n):
        assert n >= 0
        r = self.ex(1)
        while n:
            if n & 1:
                r = self.mul(r, A)
            n //= 2
            if n:
                A = self.mul(A, A)
        return r

    def sqrt(self, A):
        assert A[0] >= 0
        z = self.unit
        lo = isqrt(floorf(A[0] * z * z))
        hi = isqrt(floorf(A[1] * z * z)) + 1
        return (F(lo, z), F(hi, z))


def points():
    """Rational Poincare positions and exact true cosh(D_i), one per mark."""
    e = F(101, 100)
    beta = [F(24, 25), F(-24, 25), F(24, 25)]
    c = F(7, 25)
    es = [1 / e, F(1), e]
    a = []
    for b, z in zip(beta, es):
        cosh = (z + 1 / z) / 2
        p = (z - 1 / z) / (2 * cosh)
        y = b / cosh
        R = c / cosh
        assert p * p + y * y + R * R == 1
        a.append((p / (1 + R), y / (1 + R)))
    assert a[1] == (F(0), F(-3, 4))
    assert all(gmul(t, gc(t))[0] < F(751, 1000)**2 for t in a)
    sides = []
    for i in range(3):
        j, l = (x for x in range(3) if x != i)
        v = es[j] / es[l]
        CD = ((v + 1 / v) / 2 - beta[j] * beta[l]) / c**2
        assert CD > 1
        sides.append(CD)
    assert sides[0] == sides[2] > sides[1]
    return a, sides


def tilt_terms(mark):
    """The four A products with plus and two E terms with minus."""
    j, l = (v for v in range(3) if v != mark)
    for ex in (-1, 1):
        for ey in (-1, 1):
            v = [F(0)] * 3
            v[mark], v[j], v[l] = F(ex), -F(ex, 2) + ey, -F(ex, 2) - ey
            yield F(1, 4), v
    for e in (-1, 1):
        v = [F(0)] * 3
        v[j], v[l] = F(3 * e, 2), F(-3 * e, 2)
        yield F(-1, 2), v


def anchors(a):
    xis = ((-1, 0), (1, 0), (0, 1))
    x = [gmul(aj, gc(xi)) for aj in a for xi in xis]
    M = lcm(*(q(z).denominator for t in x for z in t))
    Ts = [tuple(int(M * z) for z in t) for t in x]
    assert [tuple(F(z, M) for z in t) for t in Ts] == x
    # y is scaled so the analytic linear terms are 1-4*T_j*y.
    bases = [gscale(t, 4) for t in Ts]
    P = [(1, 0)]
    for t in bases:
        P = poly_mul_linear(P, t)
    exc = []
    for j, t in enumerate(Ts):
        product = [(1, 0)]
        for i, z in enumerate(bases):
            if i != j:
                product = poly_mul_linear(product, z)
        exc.append([gmul(t, a) for a in product])
    return M, P, exc


def exact_zero_partial(mark, tilts, M, P, exc, N):
    exps = []
    for j, e in enumerate(tilts):
        d = F(1) if j == mark else F(5, 4)
        exps.extend([d - e / 2, d + e / 2, F(1)])
    assert len(exps) == 9 and sum(exps) == 10
    assert all(0 < p <= 2 and (4*p).denominator == 1 for p in exps)
    Q = [(0, 0)] * len(exc[0])
    for p, v in zip(exps, exc):
        Q = [gadd(t, gscale(s, int(4*p))) for t, s in zip(Q, v)]
    # Let G(4 M y)=sum_n h_n y^n/n!. Then P G' = Q G in y.
    # Multiply its degree-(n-1) relation by (n-1)!.
    h = [(1, 0)]
    norm = 1
    den = 1
    facts = [factorial(i) for i in range(N + 1)]
    for n in range(1, N + 1):
        hnew = (0, 0)
        for j in range(min(n, len(Q))):
            w = facts[n-1] // facts[n-1-j]
            hnew = gadd(hnew, gscale(gmul(Q[j], h[n-1-j]), w))
        for j in range(1, min(n, len(P))):
            w = facts[n-1] // facts[n-j-1]
            hnew = gadd(hnew, gscale(gmul(P[j], h[n-j]), -w))
        h.append(hnew)
        jump = (n * 4 * M)**2
        den *= jump
        norm = norm * jump + hnew[0]**2 + hnew[1]**2
    ans = F(norm, den)
    assert ans >= 1
    if N == 1:
        direct = (Q[0][0]**2 + Q[0][1]**2)
        assert ans == 1 + F(direct, (4*M)**2)
    return ans


def cat(k):
    return comb(2*k, k) // (k+1)


def beta1_over_pi(m, L, R):
    assert 0 <= m[0] <= m[1] < 1
    c = F(1, 2)
    power = R.ex(1)
    sub = R.ex(0)
    for l in range(1, L+1):
        power = R.mul(power, m)
        sub = R.plus(sub, R.rat(power, c * F(cat(l+1), 4**(l+2))))
        c *= F(2*l-1, 2*l+2)
    # Positive omitted sum bounded using sum(all c_l)=1 and decreasing J_j(0).
    tail = R.rat(R.mul(power, m), F(cat(L+2), 4**(L+3)))[1]
    ans = R.minus(R.ex(F(1,16)), (sub[0], sub[1]+tail))
    assert ans[0] > 0
    return ans


def side_weight(CD, L, R):
    """f_1(D)/pi and exp(-D); tightly enclosed algebraic geometry."""
    z = R.rec(R.plus(R.ex(CD), R.sqrt(R.ex(CD*CD-1))))
    assert 0 < z[0] <= z[1] < 1
    m = R.mul(z, z)
    return R.mul(R.rec(R.sqrt(z)), beta1_over_pi(m, L, R)), z


def prefactor(a, i, R):
    """Product of the exact normalized Poisson numerators of the mark."""
    C = R.ex(1)
    for j, aj in enumerate(a):
        v = R.ex((1-gmul(aj, gc(aj))[0])/2)
        C = R.mul(C, R.pow(v, 3))
        if j != i:
            C = R.mul(C, R.sqrt(v))
    assert C[0] > 0
    return C


def outward(I, digits=25):
    fac = 10**digits
    def dec(n):
        z = str(abs(n)).rjust(digits+1, "0")
        return ("-" if n < 0 else "") + z[:-digits] + "." + z[-digits:]
    return dec(floorf(I[0]*fac)), dec(ceilf(I[1]*fac))


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--N", type=int, default=256)
    parser.add_argument("--beta-terms", type=int, default=192)
    parser.add_argument("--bits", type=int, default=192)
    opts = parser.parse_args()
    N, L, B = opts.N, opts.beta_terms, opts.bits
    assert 1 <= N <= 256 and 1 <= L <= 192 and 128 <= B <= 256
    R = Real(B)
    a, sides = points()
    M, P, exc = anchors(a)
    r, A = F(5,4), F(751,1000)
    tail = (1-A*r)**(-20)*r**(-2*(N+1))/(1-r**(-2))
    result = R.ex(0)
    phase = R.ex(1)
    for i, CD in enumerate(sides):
        f_i, z_i = side_weight(CD, L, R)
        phase = R.mul(phase, R.mul(z_i,z_i))  # true k=1 phase exp(-2L_true)
        C = prefactor(a,i,R)
        mark = R.ex(0)
        for rcoeff, tilts in tilt_terms(i):
            pt = exact_zero_partial(i, tilts, M, P, exc, N)
            Z = R.rd(pt, pt+tail)
            mark = R.plus(mark, R.rat(Z, rcoeff))
        term = R.mul(R.mul(C,f_i),mark)
        print("mark", i, "stripped interval", *outward(term))
        result = R.plus(result,term)
    result = R.mul(result,phase)
    print("Fourier positive-tail cap per monomial", *outward(R.rd(0,tail)))
    print("normalized full circular mean, phase included:", *outward(result))
    print("Result stripped only common positive placement normalization and pi.")
    print("Applies to this fixed-radius orbit only, not full Haar or K5 sign.")


if __name__=="__main__":
    main()
