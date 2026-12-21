"""Check the three-normal exterior representation directly in five dimensions."""

from fractions import Fraction
from itertools import combinations, product

# Bit i selects the ith coordinate covector in a sorted wedge.
unit = {0: 1}
basis = [{1 << i: 1} for i in range(5)]
plane = {3: 1}
omega = {28: 1}
volume = {31: 1}


def scaled(c, a):
    return {m: c * t for m, t in a.items() if c * t}


def add(*terms):
    out = {}
    for a in terms:
        for m, t in a.items():
            out[m] = out.get(m, 0) + t
    return scaled(1, out)


def wedge(a, b):
    out = {}
    for i, x in a.items():
        for j, y in b.items():
            if i & j:
                continue
            sign = sum((j & ((1 << k) - 1)).bit_count() for k in range(5) if i >> k & 1)
            m = i | j
            out[m] = out.get(m, 0) + (-1) ** sign * x * y
    return scaled(1, out)


def interior(u, f):
    out = []
    for i, x in enumerate(u):
        for m, y in f.items():
            if (m >> i) & 1:
                count = (m & ((1 << i) - 1)).bit_count()
                out.append({m ^ (1 << i): (-1) ** count * x * y})
    return add(*out)


def sharp(form):
    u = [wedge(b, form).get(31, 0) for b in basis]
    assert interior(u, volume) == form
    return u


def vector(i):
    return [int(i == j) for j in range(5)]


def identify(g, p, kind, t):
    if kind == "vector":
        planar = interior(t, plane)
        key = next(iter(p))
        c = Fraction(planar.get(key, 0), p[key])
        assert scaled(c, p) == planar
        return add(scaled(c, unit), scaled(g, interior(t, omega)))
    alpha = {m: x for m, x in t.items() if m & 28}
    h = wedge(p, t).get(3, 0)
    return add(scaled(g, alpha), scaled(g**2 * h, omega))


def check_actions():
    count = 0
    for i, j, g in product(range(-2, 3), range(-2, 3), (-3, 1, 2)):
        if i == j == 0:
            continue
        p = add(scaled(i, basis[0]), scaled(j, basis[1]))
        u = [j, -i, 0, 0, 0]
        ell = (
            scaled(Fraction(-1, j), basis[0]) if j else scaled(Fraction(1, i), basis[1])
        )
        assert interior(u, plane) == p and wedge(p, ell) == plane
        args = [("vector", u), ("form", ell)]
        for k in range(2, 5):
            args.extend([("vector", vector(k)), ("form", basis[k])])
        for m, n in combinations(range(5), 2):
            f = wedge(basis[m], basis[n])
            for kind, t in args:
                before = identify(g, p, kind, t)
                if kind == "vector":
                    after = identify(g, p, "form", scaled(-1, interior(t, f)))
                else:
                    after = identify(
                        g, p, "vector", sharp(scaled(g, wedge(f, wedge(p, t))))
                    )
                if m >= 2:
                    b = sharp(wedge(plane, f))
                    assert interior(b, omega) == f
                    prediction = interior(b, before)
                elif n >= 2:
                    prediction = scaled(-g * u[m], wedge(basis[n], before))
                else:
                    prediction = {}
                assert after == prediction
                count += 1
    print("five-dimensional actions", count)


def ordered(g, labels):
    out = unit
    for i, t in enumerate(labels):
        out = wedge(out, scaled((-1) ** (i * next(iter(t)).bit_count()), t))
    return out.get(28, 0)


def verify_transfer():
    for g in (-3, 1, 2):
        transverse = [scaled(g, b) for b in basis[2:]]
        area = scaled(g**2, omega)
        for n in (3, 4):
            mixed = ordered(g, [unit] * (n - 3) + transverse)
            planar = ordered(g, [unit] * (n - 1) + [area])
            assert mixed == (-1) ** n * g**3
            assert g * planar == -mixed
    print("ordered ratios times g, arity 3 and 4", -1, -1)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    check_actions()
    verify_transfer()
