"""Half-integral tetrahedral pi-cubed by positive stars and three corner residues."""

from functools import cache
from hashlib import sha256
from itertools import product, permutations
from fractions import Fraction as F
from math import comb, factorial, prod
from pathlib import Path
import json, sys


@cache
def g(n):
    assert n >= 0
    return F(factorial(2 * n), 4**n * factorial(n))


def binomial(c, i):
    return comb(c, i) if c >= 0 else (-1) ** i * comb(i - c - 1, i)


@cache
def residual(h, c, k):
    return sum(
        (-1) ** (h - j + k - j) * 2**j * comb(h, j) * binomial(c, k - j)
        for j in range(min(k, h) + 1)
    )


@cache
def corner(h, a, b, c):
    if a >= 0 or b >= 0:
        return 0
    r, s = -1 - a, -1 - b
    return sum(
        (-2) ** (j + k)
        * comb(h, j)
        * comb(h, k)
        * comb(r + s - j - k, r - j)
        * residual(h, c, r + s - j - k)
        for j in range(min(r, h) + 1)
        for k in range(min(s, h) + 1)
    )


@cache
def triple(h, v):
    a, b, c = v
    return corner(h, a, b, c) + corner(h, b, c, a) + corner(h, a, c, b)


@cache
def terms(h, v):
    maxima = [max(x, -1 - x) for x in v]

    def picks(n):
        return [
            (i, comb(n + i, 2 * i) * factorial(2 * i) // (2**i * factorial(i)))
            for i in range(n + 1)
        ]

    return [
        (i, j, k, factorial(h - 1 - i - j - k) * u * v * w)
        for (i, u), (j, v), (k, w) in product(*(picks(n) for n in maxima))
    ]


def from_star(m, t, s):
    h = m - 1
    b = sum(t) - m - 1
    assert b >= 0
    # The three opposite rim powers are integral, integral and f+1/2.
    v = tuple(m - sum(t) + x for x in t)
    a, b0, c = [int(2 * y - 2 * m) - x - 1 for x, y in zip(v, s)]
    scale = (
        F(2) ** (4 - 3 * m)
        / 3
        * prod(g(m - y) for y in s[:2])
        * factorial(m - int(s[2]) - 1)
        / (g(m) * factorial(m - 1) * g(b))
    )
    integer = sum(
        f * triple(h, tuple(sorted((a - i, b0 - j, c - k))))
        for i, j, k, f in terms(h, v)
    )
    return scale * integer


def inventory(m):
    for a, b, c, d, e in product(range(1, m + 1), repeat=5):
        f = 3 * m + 1 - a - b - c - d - e
        if not 0 <= f < m:
            continue
        if max(a + c + e, b + d + e, f + a + b, f + c + d) > 2 * m:
            continue
        if (a, b, c, d) > min((b, a, d, c), (c, d, a, b), (d, c, b, a)):
            continue
        yield (F(2 * f + 1, 2), a, b, c, d, e)


def canonical(matrix):
    return min(
        tuple(sorted(rows))
        for rows in map(tuple, (zip(*P) for P in permutations(matrix)))
    )


def square(m, rec):
    f, a, b, c, d, e = rec
    n = int(f)
    alpha = (d - 1, c - 1, n + a + b - m - 1)
    beta = (b - 1, a - 1, n + c + d - m - 1)
    p = 2 * m - 2 - e
    gamma = tuple(p - x - y for x, y in zip(alpha, beta))
    return alpha, beta, gamma


@cache
def extended_g(t):
    return g(t) if t >= 0 else (-1) ** (-t) / g(-t)


def level(m, full=True):
    digest = sha256()
    signs = [0] * 3
    doubles = forced = 0
    extra = []
    normalized = {}
    symmetry = {}
    for rec in inventory(m):
        f, a, b, c, d, e = rec
        candidates = [((a, c, e), (d, b, f)), ((b, d, e), (c, a, f))]
        values = [from_star(m, t, s) for t, s in candidates if sum(t) > m]
        if len(values) == 2:
            assert values[0] == values[1]
            doubles += 1
        v = values[0]
        signs[1 + (v > 0) - (v < 0)] += 1
        if int(f) + min(a + b, c + d) <= m:
            assert not v
            forced += 1
        else:
            rows = square(m, rec)
            assert min(map(min, rows)) >= 0
            A, B, C = rows
            u = (
                v
                * factorial(A[2])
                * factorial(B[2])
                * extended_g(m - 1 - C[0])
                * extended_g(m - 1 - C[1])
            )
            cap = canonical(rows)
            dual = canonical(tuple(zip(*rows)))
            key = min(cap, dual)
            assert normalized.setdefault(key, u) == u
            if v == 0:
                symmetry.setdefault(key, {}).setdefault(cap, 0)
                symmetry[key][cap] += 1
        if not v and int(f) + min(a + b, c + d) > m:
            row = dict(powers=[str(f), a, b, c, d, e])
            if full:
                import odd_three_point

                u, w = odd_three_point.tetrahedron(
                    (f, a, b), (c, e, d), F(2 * m + 1, 2)
                )
                assert u > 0 and not w
                row["pi"] = str(u)
            extra.append(row)
        digest.update(f"{rec} {v}\n".encode("ascii"))
    for f in [terms, residual, corner, triple]:
        f.cache_clear()
    return dict(
        q=str(F(2 * m + 1, 2)),
        orbits=sum(signs),
        signs=signs,
        forced=forced,
        both_stars=doubles,
        transpose_classes=len(normalized),
        exceptions_by_square=[
            dict(line=sum(key[0]), representative=key, split=sorted(values.values()))
            for key, values in sorted(symmetry.items())
        ],
        exceptional=extra,
        sha256=digest.hexdigest(),
    )


def family():
    import sympy as S

    r, s, t, x = S.symbols("r s t x")
    X = S.Matrix(
        [
            [0, 1, 0, x, 1],
            [1, 0, r, s, t],
            [0, r, 0, 1, 1],
            [x, s, 1, 0, 1],
            [1, t, 1, 1, 0],
        ]
    )
    polynomial = S.expand(-X.det() / 2)
    assert (
        S.expand(
            polynomial
            - ((1 - r) * (1 - x * r - (1 - x) * s) + t * (1 - x) * (1 - x * r))
        )
        == 0
    )
    a, b, n, k = S.symbols("a b n k")
    numerator = (
        b * (b + 1) * (n - a) * (n - a + 1)
        - 2 * a * (b + 1) * (n - b) * (n - a + 1)
        + a * (a - 1) * (n - b) * (n - b - 1)
    )
    L = k * (k + 1) / 2
    assert (
        S.expand(numerator.subs(b, a + k) - 2 * n * (a * a + k * a + L - (a - L) * n))
        == 0
    )
    assert (
        S.expand(
            numerator.subs({b: a + k, n: a + L + k + S.Rational(1, 2)}).subs(
                a, L + 2 * L * (L + k + 1)
            )
        )
        == 0
    )
    for k in [1, 2]:
        L = k * (k + 1) // 2
        a = L + 2 * L * (L + k + 1)
        m = a + L + k + 2
        assert (
            from_star(m, (a + k + 2, a + 1, 2 * L + k + 1), (2, 2, F(2 * m - 5, 2)))
            == 0
        )


if __name__ == "__main__":
    family()
    for fn in [terms, residual, corner, triple]:
        fn.cache_clear()
    base = Path(__file__).resolve().parents[2] / "explore/circuit-general"
    sys.path.insert(0, str(base / "cores"))
    sys.path.insert(0, str(base / "tetrahedral-residue"))
    target = json.loads((base / "tetrahedral-residue/odd.json").read_text())
    rows = []
    for m in range(2, 19):
        row = level(m)
        print(
            m,
            row["orbits"],
            row["signs"],
            row["both_stars"],
            len(row["exceptional"]),
            file=sys.stderr,
            flush=True,
        )
        if m <= 12:
            ref = target[m - 2]
            assert all(
                row[k] == ref[k] for k in ("q", "orbits", "signs", "forced", "sha256")
            )
            assert [u["powers"] for u in row["exceptional"]] == ref["exceptional"]
        else:
            from odd import expansion

            h = m - 1
            inventory_by_e = [[] for _ in range(m + 1)]
            for entry in row["exceptional"]:
                inventory_by_e[entry["powers"][-1]].append(entry["powers"])
            if any(inventory_by_e):
                for j, pol in enumerate(expansion(h)):
                    if 2 * h - j <= m:
                        for entry in inventory_by_e[2 * h - j]:
                            assert int(pol[tuple(i - 1 for i in entry[1:5])]) == 0
        rows.append(row)
    print(json.dumps(rows, indent=1))
