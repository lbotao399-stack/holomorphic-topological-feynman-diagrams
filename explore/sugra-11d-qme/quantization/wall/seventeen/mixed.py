"""The E8 tetrahedron with chains of lengths 6,5,5. All arithmetic is integral."""

from itertools import combinations, product


def roots():
    for i, j in combinations(range(8), 2):
        for a, b in product((-2, 2), repeat=2):
            v = [0] * 8
            v[i], v[j] = a, b
            yield tuple(v)
    for v in product((-1, 1), repeat=8):
        if sum(v) % 4 == 0:
            yield v


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def mul(a, b):
    s, t = a
    u, v = b
    return (s * u - t * v, s * v + t * u)


def prod(*items):
    it = iter(items)
    ans = next(it)
    for t in it:
        ans = mul(ans, t)
    return ans


def add(*items):
    return tuple(map(sum, zip(*items)))


def diff(a, b):
    return (a[0] - b[0], a[1] - b[1])


def row(r):
    # Five times the reflection in v=(1,0,1,0,1,0,1,1).
    w = 2 * (r[0] + r[2] + r[4] + r[6] + r[7])
    return tuple((5 * r[i] - w, 5 * r[i + 1]) for i in (0, 2, 4)) + (
        (r[6] - r[7], 0),
    )


def det(a, b, c, k):
    return add(
        mul(a[k], diff(mul(b[0], c[1]), mul(c[0], b[1]))),
        mul(b[k], diff(mul(c[0], a[1]), mul(a[0], c[1]))),
        mul(c[k], diff(mul(a[0], b[1]), mul(b[0], a[1]))),
    )


def cartan():
    R = list(roots())
    assert len(set(R)) == 240 and all(dot(r, r) == 8 for r in R)
    adj = [{j for j, s in enumerate(R) if dot(r, s) == 4} for r in R]
    labels = [row(r) for r in R]
    tests = [(0, 0)] * 2
    count = 0
    for i, J in enumerate(adj):
        a = labels[i]
        for j in J:
            b = labels[j]
            # Symmetry b <-> c. The two determinants have even total degree.
            for k in J & adj[j]:
                if k <= j:
                    continue
                count += 2
                c = labels[k]
                d = det(a, b, c, 2)
                e = det(a, b, c, 3)
                if not any(d) or not any(e):
                    continue
                x, y, z = a[0], b[0], c[0]
                p = prod(x, x, y, z)
                dp = add(
                    prod((2, 0), x, a[3], y, z),
                    prod(x, x, b[3], z),
                    prod(x, x, y, c[3]),
                )
                tests[0] = add(tests[0], prod((2, 0), d, d, e, e, p))
                tests[1] = add(tests[1], prod((2, 0), d, d, d, e, dp))
    assert count == 362880
    print("ordered triples", count)
    for shape, val in zip(("842", "743"), tests):
        assert any(val)
        print(shape, "doubled roots", val)
        assert all(t % (1 << 18) == 0 for t in val)
        print(shape, "kinetic form", tuple(t // (1 << 18) for t in val))


def branch():
    shapes = set()
    for u in ((7, 4, 4), (8, 4, 3)):
        for pair in combinations(range(5), 2):
            target = tuple(x + (i in pair) for i, x in enumerate(u + (0, 0)))
            if sorted(target, reverse=True) != list(target):
                continue
            for t in ((8, 4, 2), (7, 4, 3)):
                if any(i < j for i, j in zip(u, t)):
                    continue
                diffs = tuple(i - j for i, j in zip(target, t + (0, 0)))
                if max(diffs) > 1 or target in shapes:
                    continue
                shapes.add(target)
                print(t, u, tuple(i for i in target if i))
    assert len(shapes) == 8


if __name__ == "__main__":
    cartan()
    branch()
