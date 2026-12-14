"""Fourth-order ghost liftability on the degree-three row."""

import json
from pure_three_rank import attempt, family, poles, b, one, add
from special_fourth import TAD, spoke_terms
from math import perm


def four(m):
    odds = [i for i in m if i[0] == 5]
    assert len(odds) == 1 and poles(m) == (-1, -1)
    g = odds[0]
    w = tuple(i for i in m if i[0] in (1, 2))
    assert len(w) == 2 and m[:8] == ((0, 0),) * 8
    out = {}

    def put(rest, X, c):
        v = list(rest) + list(X) + [g]
        if X[0] == g:
            return
        if X[0] > g:
            c = -c
        add(out, tuple(sorted(v)), c)

    put(((0, 0),) * 4 + w, ((5, 4),), perm(8, 4) * TAD[(0, 0, 0, 0)] * (1 + b**5))
    for f, d in w:
        q = one if f == 1 else b**5
        put(((0, 0),) * 3 + w, ((f + 2, 2), (f, 2)), -perm(8, 5) * q / 180)
        for power in [0, d]:
            rest = w if not power else tuple(t for t in w if t != (f, d))
            for (j, r), c in spoke_terms((power, 0, 0, 0, 0)).items():
                put(
                    ((0, 0),) * 4 + rest,
                    ((5, j), (f, r)),
                    (1 if power else -1) * perm(8, 4) * c * q,
                )
    return out


def extras(n):
    cols = []
    for j in range(n, 2, -1):
        if n - j == 2:
            w = [(1, 1, one)]
        elif n - j == 3:
            w = [(2, 1, b), (1, 2, -one)]
        else:
            continue
        v = {}
        for r, s, c in w:
            m = ((0, 0),) * 8 + ((1, r), (2, s), (5, j))
            for key, col in [(0, four(m)), (1, family(m, True))]:
                for t, h in col.items():
                    add(v, (key, t), h * c)
        cols.append(v)
    return cols


def test(n):
    columns = extras(n)
    f, first = attempt(n + 2, extra=columns)
    g, second = attempt(n + 2, 1, extra=columns)
    assert first == second
    h = f.gcd(g)
    from flint import fmpq_poly as P

    h = h.gcd(P(h.coeffs()[::-1]))
    out = {}
    assert first["extension"] == 2 * (n - 5)
    for p, _ in h.factor()[1]:
        if p in (b, b + 1, b - 1, b * b + 1, 2 * b + 1):
            continue
        assert p in (b + 2, b * b + 4 * b + 1)
        t = attempt(n + 2, modulus=p, extra=columns)[1]
        assert t["extension"] == 2 * (n - 5)
        out[str(p)] = t
    assert str(b + 2) in out
    return dict(n=n, generic=first, reciprocal_factors=str(h.factor()[1]), special=out)


if __name__ == "__main__":
    print(json.dumps([test(5), test(6)], indent=2))
