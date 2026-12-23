"""The weight-nine scalar cohomology of three-variable divergence-free jets."""

from collections import Counter
from itertools import combinations, permutations
from random import Random


def exps(w):
    for i in range(w + 1):
        for j in range(w + 1 - i):
            yield i, j, w - i - j


def dimensions():
    char = Counter()
    for j in range(2, 14):
        for v in exps(j):
            for k in range(3):
                w = list(v)
                w[k] -= 1
                char[tuple(w)] += 1
        char.subtract(exps(j - 1))
    assert min(char.values()) >= 0
    source = Counter({(0, 0, 0, 0): 1})
    for v, m in char.items():
        if not m:
            continue
        for _ in range(m):
            extra = Counter()
            for (length, x, y, z), q in source.items():
                a, b, c = x + v[0], y + v[1], z + v[2]
                if a + b + c > 12 or length >= 5:
                    continue
                extra[length + 1, a, b, c] += q
            source.update(extra)

    def sign(p):
        return (-1) ** sum(i > j for n, i in enumerate(p) for j in p[n + 1 :])

    def inv(h, j):
        r = 0
        for subset in combinations(range(3), j):
            for p in permutations(range(3)):
                v = tuple(3 + int(i in subset) + p[i] - i for i in range(3))
                r += sign(p) * source[h, *v]
        return r

    for h in range(6):
        v = [inv(h, j) for j in range(4)]
        total = v[3] - v[2] + v[1] - v[0]
        print("h", h, "translations", *v, "integrated", total)
        assert total == (14 if h == 5 else 0)
        if h < 3:
            assert not any(v)


p = 1009


def det(a, b, c):
    return sum(a[k] * (b[k - 2] * c[k - 1] - b[k - 1] * c[k - 2]) for k in range(3)) % p


def dot(a, b):
    return sum(x * y for x, y in zip(a, b)) % p


def vec(u, v, a, b):
    return tuple((a * x + b * y) % p for x, y in zip(u, v))


def trial(rng):
    mom = [tuple(rng.randrange(p) for _ in range(3)) for i in range(5)]
    mom.append(tuple(-sum(v[k] for v in mom) % p for k in range(3)))
    u = []
    for v in mom:
        w = [rng.randrange(p) for _ in range(3)]
        a = tuple((v[k - 2] * w[k - 1] - v[k - 1] * w[k - 2]) % p for k in range(3))
        assert not dot(a, v)
        u.append(a)
    for i, j in combinations(range(6), 2):
        keep = [k for k in range(6) if k != i and k != j]
        x = [vec(mom[i], mom[j], 1, 1)] + [mom[k] for k in keep]
        y = [vec(u[j], u[i], dot(mom[j], u[i]), -dot(mom[i], u[j]))] + [
            u[k] for k in keep
        ]
        assert all(not dot(a, b) for a, b in zip(x, y))
        D = {abc: det(*(x[l] for l in abc)) for abc in permutations(range(5), 3)}
        P = [[dot(a, b) for b in y] for a in x]
        yield (-1) ** (i + j), D, P


def rows():
    rng = Random(4848)
    perms = [
        (s, (-1) ** sum(s[i] > s[j] for i, j in combinations(range(5), 2)))
        for s in permutations(range(5))
    ]
    triplets = list(combinations(range(5), 3))
    trials = [list(trial(rng)) for _ in range(21)]
    basis = {}
    for attempt in range(101):
        g = [(i + rng.randrange(1, 5)) % 5 for i in range(5)]
        triangles = [rng.choice(triplets) for _ in range(4)]
        c = Counter(g)
        c.update(k for t in triangles for k in t)
        if min(c[i] for i in range(5)) < 2:
            continue
        alts = [
            (
                sgn,
                tuple(tuple(q[k] for k in t) for t in triangles),
                tuple((q[g[i]], q[i]) for i in range(5)),
            )
            for q, sgn in perms
        ]
        vecs = []
        for test in trials:
            val = 0
            for sign, D, P in test:
                for sgn, (a, b, c, d), (
                    (e, f),
                    (h, j),
                    (ell, m),
                    (n, o),
                    (r, s),
                ) in alts:
                    val += (
                        sign
                        * sgn
                        * D[a]
                        * D[b]
                        * D[c]
                        * D[d]
                        * P[e][f]
                        * P[h][j]
                        * P[ell][m]
                        * P[n][o]
                        * P[r][s]
                    )
            vecs.append(val % p)
        for i in range(len(vecs)):
            v = vecs[i]
            if not v:
                continue
            if i in basis:
                vecs = [(a - v * b) % p for a, b in zip(vecs, basis[i])]
            else:
                basis[i] = [a * pow(v, -1, p) % p for a in vecs]
                break
        if len(basis) == 14:
            break
    print(
        "six-wave tests",
        len(trials),
        "prime",
        p,
        "rank",
        len(basis),
        "draws",
        attempt + 1,
    )
    assert len(basis) == 14


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions are required")
    dimensions()
    rows()
