"""Exact checks for the support reduction in README.md. Python 3 standard library."""
from collections import Counter
from fractions import Fraction
from itertools import product
from math import factorial


def add(out, key, value):
    out[key] += value
    if not out[key]:
        del out[key]


def replace(t, i, value):
    return t[:i] + (value,) + t[i + 1:]


def lower(monomial, i, power):
    return replace(monomial, i, monomial[i] - power)


def sign(i):
    return -1 if i % 2 else 1


def remove_bit(bits, i):
    return sign((bits & ((1 << i) - 1)).bit_count())


def top(width):
    return (1 << width) - 1


def constant(f, a):
    # One-variable projection onto the normalized no-f representative.
    if f > a:
        return 0
    return sign(f) * factorial(a) // factorial(a - f)


def vertical(z):
    # Monomial key: exponents of f, exponents of xi, exterior mask of theta.
    out = Counter()
    for (fs, xs, theta), c in z.items():
        for i, a in enumerate(xs):
            if theta >> i & 1:
                continue
            higher = theta | (1 << i)
            d = c * remove_bit(theta, i)
            add(out, (lower(fs, i, -1), xs, higher), d)
            if a:
                add(out, (fs, lower(xs, i, 1), higher), a * d)
    return out


def split(z):
    out = Counter()
    for (fs, xs, theta), c in z.items():
        if theta == top(len(fs)):
            for i, l in enumerate(fs):
                c *= constant(l, xs[i])
            if c:
                add(out, ((0,) * len(fs), tuple(a-l for a, l in zip(xs, fs)), theta), c)
    return out


def homotopy(z):
    out = Counter()
    for (fs, xs, theta), c in z.items():
        for i in range(len(fs)):
            if not theta >> i & 1:
                break
            l, a = fs[i], xs[i]
            for j in range(min(l, a+1)):
                key = (lower(fs, i, j+1), lower(xs, i, j), theta ^ (1 << i))
                add(out, key, c * sign(i) * constant(j, a))
            c *= constant(l, a)
            if not c:
                break
            fs, xs = lower(fs, i, l), lower(xs, i, l)
    return out


def euler_homotopy(z):
    # Equivariant splitting of eta * (partial_xi + f).
    # Apply sum_{j>=0} h_0 (-N_0 h_0)^j without expanding in f.
    out = Counter()
    while z:
        nxt = Counter()
        for (fs, xs, t), c in z.items():
            degree = sum(fs)+len(fs)-t.bit_count()
            for i, p in enumerate(fs):
                if not p or not t >> i & 1:
                    continue
                f, eta = lower(fs, i, 1), t ^ (1 << i)
                d = c * remove_bit(t, i) * Fraction(p, degree)
                add(out, (f, xs, eta), d)
                for j, a in enumerate(xs):
                    if a and not eta >> j & 1:
                        key = (f, lower(xs, j, 1), eta | (1 << j))
                        add(nxt, key, -d * a * remove_bit(eta, j))
        z = nxt
    return out


def contraction_tests(h):

    count = 0
    for n, bound in ((1, 10), (2, 4), (3, 2)):
        for indices in product(range(bound + 1), repeat=2*n):
            f, x = indices[:n], indices[n:]
            for t in range(1 << n):
                z = Counter({(f, x, t): 1})
                hz = h(z)
                lhs = vertical(hz)
                lhs.update(h(vertical(z)))
                lhs.update(split(z))
                assert {k: v for k, v in lhs.items() if v} == z
                assert not h(hz) and not split(hz)
                assert not h(split(z))
                assert not vertical(vertical(z))
                count += 1
    # Check the augmented Cech kernel and the derivative identity.
    for n in range(35):
        I = sign(n) * factorial(n)
        assert sign(n+1)*factorial(n+1) == (-n-1)*I
        assert I + (n*sign(n-1)*factorial(n-1) if n else 0) == int(n == 0)
    print(h.__name__, "tensor contraction:", count, "monomials; Cech kernels:", 35)


def toy_lift(h, extra_poles):
    # Ten pure f_i D_i actions, D_i = odd differentiation by u_i.
    # Top translation product precedes u_1 ... u_10. A quadratic
    # replacement or transport cannot occur in this test. Group by
    # surviving u word and keep all homotopy branches, in both orders
    # of the u word, with zero or one extra input pole.
    n = 10
    zero = (0,) * n
    count = 0
    for permutation in (tuple(range(n)), tuple(reversed(range(n)))):
        for extra in extra_poles:
            x = zero if extra < 0 else lower(zero, extra, -1)
            start = (zero, x, top(n), top(n))
            z = Counter({start: -1 if extra >= 0 else 1})
            for _ in range(n):
                tmp = Counter()
                for (fs, xs, t, u), c in z.items():
                    for j, i in enumerate(permutation):
                        if u >> j & 1:
                            coef = -c * sign(t.bit_count()+5) * remove_bit(u, j)
                            v = h({(lower(fs, i, -1), xs, t): coef})
                            for k, d in v.items():
                                add(tmp, k + (u ^ (1 << j),), d)
                z = tmp
            result = z[zero, zero, 0, 0]
            # Independent ordered D_1 ... D_10 evaluation, rightmost first.
            slots = list(permutation)
            target = 1
            for i in reversed(range(n)):
                target *= sign(slots.index(i))
                slots.remove(i)
            assert result == (target if extra == -1 else 0)
            count += 1
    print(h.__name__, "tenfold lift:", count, "ordered and reversed tests")


def augmented_test():
    # Genuine twisted auxiliary differential in one coordinate.
    # Qf=z (odd), Qz=0, so the extra multiplication term xi*z is active.
    # Differential is theta*(d_xi+f) + z*(d_f+xi) in this order.
    def differential(z):
        out = Counter()
        for (l, a, theta, ghost), c in z.items():
            if not theta:
                add(out, (l+1, a, 1, ghost), c)
                if a:
                    add(out, (l, a-1, 1, ghost), c * a)
            if not ghost:
                add(out, (l, a+1, theta, 1), c * sign(theta))
                if l:
                    add(out, (l-1, a, theta, 1), c * sign(theta) * l)
        return out

    def project(z):
        out = Counter()
        for (l, a, theta, ghost), c in z.items():
            if theta:
                add(out, (l-a-1, 1, ghost), c * sign(a) * factorial(a))
            elif not a:
                add(out, (l, 0, ghost), c)
        return out

    def cech(z):
        out = Counter()
        for (power, cover, ghost), c in z.items():
            if not cover:
                add(out, (power, 1, ghost), c)
            if not ghost:
                add(out, (power-1, cover, 1), c * sign(cover) * power)
        return out

    count = 0
    for key in product(range(12), range(12), range(2), range(2)):
        z = {key: 1}
        assert not differential(differential(z))
        assert project(differential(z)) == cech(project(z))
        count += 1
    print("moving f: square and Cech chain equations", count)


def profiles(d, W, relative):
    # Degree d includes support shift. Keep only nonnegative excess
    # weight with the correct parity, without requiring invariants.
    for s in range(6):
        for l in range(1 if relative else 25):
            for b in range(W+1):
                m = d + b - s - l
                for x in range(m+1):
                    y = m-x
                    extra = W + 2*s - 10 - b - 2*x - y
                    if extra < 0 or extra % 2 or (not m and extra):
                        continue
                    assert 2*b+x <= W-d-10+3*s+l
                    yield (s, b, l, x, y)


def check_profiles():
    # Top projection through the shifts of Q. Multiplication by f is
    # counted only if the indicated power can be absorbed by a pole.
    incoming = set()
    for s, b, l, x, y in profiles(16, 25, True):
        for step, ds, db in (("transport", 1, 0), ("on f", 1, 1),
                             ("quadratic", -1, -2), ("positive", 0, 0),
                             ("constant", 0, -1)):
            if (s+ds, b+db) == (5, 0):
                incoming.add((step, x+y, 25+2*s-10-b))
    assert incoming == {("transport", 12, 23), ("positive", 11, 25),
                        ("constant", 12, 24)}
    print("relative incoming:", sorted(incoming))
    for k in range(2, 8):
        W, d = 10*k-15, 9+2*k
        for relative in (True, False):
            bounds = [max((b for _, b, *_ in profiles(j, W, relative)), default=-1)
                      for j in (d-1, d, d+1)]
            if k == 4 and relative:
                assert bounds == [7, 6, 6]
            print("order", k, "relative" if relative else "absolute", "profile bounds", bounds)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    contraction_tests(homotopy)
    contraction_tests(euler_homotopy)
    augmented_test()
    toy_lift(homotopy, range(-1, 10))
    toy_lift(euler_homotopy, (-1, 0, 9))
    check_profiles()
