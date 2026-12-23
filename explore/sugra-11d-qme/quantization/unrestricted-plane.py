"""Normal Ward bases at arbitrary currents and the count in the four-hard test."""

from itertools import combinations, product
from math import comb


def wedge(form, other):
    result = {}
    for left, x in form.items():
        for right, y in other.items():
            if set(left).intersection(right):
                continue
            key = tuple(sorted(left + right))
            sign = (-1) ** sum(i > j for i in left for j in right)
            result[key] = result.get(key, 0) + sign * x * y
    return {key: a for key, a in result.items() if a}


def one(u):
    return {(i,): x for i, x in enumerate(u) if x}


def contraction(u, form):
    result = {}
    for indices, x in form.items():
        for j, i in enumerate(indices):
            key = indices[:j] + indices[j + 1 :]
            result[key] = result.get(key, 0) + (-1) ** j * u[i] * x
    return {key: a for key, a in result.items() if a}


def sharp(f):
    return tuple(
        (-1) ** j * f.get(tuple(i for i in range(5) if i != j), 0) for j in range(5)
    )


def dot(v, w):
    return sum(x * y for x, y in zip(v, w, strict=True))


def ward_basis():
    nu = {(2, 3, 4): 1}
    count = 0
    shears = 0
    for a, b, c, d in ((1, 0, 1, 2), (2, 3, -1, 1), (3, -5, 2, 1)):
        assert a * c + b * d == 1
        up = (b, -a, 0, 0, 0)
        ell = (-d, c, 0, 0, 0)
        assert dot(ell, up) == -1
        for v in product(range(-2, 3), repeat=3):
            p = (a, b) + v
            normal = [(0, 0) + t for t in ((1, 0, 0), (0, 1, 0), (0, 0, 1))]
            lifted = [(-u * c, -u * d) + t[2:] for u, t in zip(v, normal, strict=True)]
            for t, t0 in zip(lifted, normal, strict=True):
                assert dot(p, t) == dot(ell, t) == 0
                assert dot(t, ell) == 0
                for alpha in normal:
                    assert dot(alpha, t) == dot(alpha, t0)
                    assert not dot(alpha, up)
            for base, target in zip(normal, lifted, strict=True):
                f = contraction(base, nu)
                assert not contraction(up, f)
                assert sharp(wedge(f, wedge(one(p), one(ell)))) == target
                for alpha in normal:
                    result = sharp(wedge(f, wedge(one(p), one(alpha))))
                    assert result == tuple(dot(alpha, base) * q for q in up)
                    assert not wedge(f, contraction(alpha, nu))
                for t, t0 in zip(lifted, normal, strict=True):
                    assert contraction(t, f) == contraction(t0, f)
                count += 1
            for shift in (((2, 3), (1, -1), (0, 2)), ((1, 0), (-3, 2), (5, -2))):
                for i, (e, f) in enumerate(shift):
                    new = v[i] + e * a + f * b
                    dx, dy = -v[i] * c - e + new * c, -v[i] * d - f + new * d
                    assert dx * a + dy * b == 0
                    assert dx == b * (f * c - e * d)
                    assert dy == -a * (f * c - e * d)
                    shears += 1
    print("arbitrary incoming current, normal Ward generators", count)
    print("shear corrections in the plane-vector line", shears)


def degree_tests():
    cases = 0
    for j in range(26):
        for h in range(2, min(2 * j + 3, 8) + 1):
            m = 2 * j + 3 - h
            for i, l, k in combinations(range(h + 3), 3):
                counts = (i, l - i - 1, k - l - 1, h + 2 - k)
                n0, n1, n2, n3 = counts
                assert sum(counts) == h
                t = n1 + 2 * n2 + 3 * n3
                if (m + n1 + n3) % 2 == 0 or t < 3:
                    continue
                det = j + (m + n1 + n3 - 1) // 2
                normal = 3 * det - 2 * m - n1 + n2
                plane = 2 * det + 2 * n0 - 2 * n3
                assert t % 2 == h % 2
                assert normal == 2 * j + (h - 6 + t) // 2
                assert plane == 4 * j + h + 2 - t
                if h + t == 6:
                    assert normal == 2 * j
                    assert plane == 4 * j + 2 * (h - 2)
                assert h + t >= 6
                cases += 1
    print("vertex homogeneity and parity cases", cases)
    for n in range(2, 202, 2):
        v, e = 5 * n + 2, 6 * n + 1
        assert (2 * e + 4) + (3 * e + 3) == 6 * v
        assert 3 * v - (2 * e + 4) == 3 * n
        assert (3 * e + 3) - 3 * v == 3 * n
    print("saturated edge and hard-flag counts, even loops through", n)


def exterior_tests():
    # The contractions on the tensor product are contraction by three
    # independent diagonal vectors. Use them as the first three basis axes.
    pairs = 0
    for h in range(2, 9):
        for t in range(3 * h + 1):
            dimension = comb(3 * h - 3, t - 3) if t >= 3 else 0
            assert dimension == sum(
                (-1) ** j * comb(3, j) * comb(3 * h - j, t) for j in range(4)
            )
            if t <= 3:
                assert dimension == int(t == 3)
            pairs += 1
    print("hard exterior invariant dimensions", pairs)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    ward_basis()
    degree_tests()
    exterior_tests()
