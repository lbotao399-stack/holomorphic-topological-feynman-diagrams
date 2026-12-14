"""Laurent pairings, centered moment relations and a six-point discriminant."""

from collections import Counter
from fractions import Fraction as F
from functools import cache
from itertools import combinations, product
from json import dumps
from math import comb, factorial as fac, prod

import sympy as s


def monomials(n):
    return [(i, j, n - i - j) for i in range(n + 1) for j in range(n - i + 1)]


def multi(a):
    return prod(fac(i) for i in a)


@cache
def sphere(alpha):
    # Probability density 2 on the triangle x,y>=0, x+y<=1.
    a, b, c = alpha
    value = 2 * sum(
        (-1) ** (i + j)
        * comb(c, i)
        * comb(c - i, j)
        * F(fac(a + i) * fac(b + j), fac(a + b + i + j + 2))
        for i in range(c + 1)
        for j in range(c - i + 1)
    )
    normalized = value * F(fac(sum(alpha) + 2), 2 * multi(alpha))
    assert normalized == 1
    return normalized


def add(a, b):
    return tuple(i + j for i, j in zip(a, b))


def convolution(a, b):
    c = Counter()
    for i, u in a.items():
        for j, v in b.items():
            c[add(i, j)] += u * v
    return {k: v for k, v in c.items() if v}


def dseries(moments):
    # exp(sum (-1)^(r-1) t^r Tr(f^r)/r)
    out = [F(1)]
    for n in range(1, len(moments) + 1):
        out.append(
            sum((-1) ** (j + 1) * moments[j - 1] * out[n - j] for j in range(1, n + 1))
            / n
        )
    return out


def link(n):
    points = [(2 * j - n + 1, j * j, j**3 + 1) for j in range(n)]
    pts = [
        tuple(n * v - sum(x[i] for x in points) for i, v in enumerate(p))
        for p in points
    ]
    assert all(sum(x[i] for x in pts) == 0 for i in range(3))

    @cache
    def moment(a):
        return sphere(a) * sum(prod(x**r for x, r in zip(pt, a)) for pt in pts)

    x, y, z, t = s.symbols("x y z t")
    tag = s.Matrix([[1 + x, y**2], [z - x, x * y + 2 * z]])
    powers = [{(0, 0, 0): 2}, s.Poly(tag.trace(), x, y, z).as_dict()]
    det = s.Poly(tag.det(), x, y, z).as_dict()
    for _ in range(2 * n + 1):
        result = Counter(convolution(powers[1], powers[-1]))
        result.subtract(convolution(det, powers[-2]))
        powers.append({a: b for a, b in result.items() if b})
    values = dseries(
        [sum(F(c) * moment(a) for a, c in poly.items()) for poly in powers[1:]]
    )
    exact = s.Poly(
        prod((s.eye(2) + t * tag.subs(dict(zip((x, y, z), p)))).det() for p in pts), t
    )
    assert all(v == exact.nth(i) for i, v in enumerate(values))
    return dict(
        N=n,
        degree_bound=2 * n,
        top=int(values[2 * n]),
        trailing_zeros=len(values) - 2 * n - 1,
    )


zero = (0, 0, 0)


@cache
def partitions(w, lower=zero):
    # Vector partitions = monomials in the unrestricted multisymmetric generators.
    if w == zero:
        return ((),)
    out = []
    for a in product(*(range(i + 1) for i in w)):
        if a == zero or a < lower:
            continue
        tail = tuple(i - j for i, j in zip(w, a))
        out.extend((a, *p) for p in partitions(tail, a))
    return tuple(out)


@cache
def relation(letters):
    # Set partitions with the signed cyclic order count on each block.
    if not letters:
        return {(): 1}
    h, *rest = letters
    result = Counter()
    for mask in range(1 << len(rest)):
        a = h
        rem = []
        for j, v in enumerate(rest):
            if mask >> j & 1:
                a = add(a, v)
            else:
                rem.append(v)
        if sum(a) < 2:
            continue
        count = mask.bit_count()
        for m, u in relation(tuple(rem)).items():
            result[tuple(sorted((a, *m)))] += (-1) ** count * fac(count) * u
    return {m: u for m, u in result.items() if u}


def centered(n, w):
    cols = [p for p in partitions(w) if all(sum(a) >= 2 for a in p)]
    rows = {}
    for p in partitions(w):
        if len(p) >= n + 1:
            for subset in set(combinations(p, n + 1)):
                remaining = list(p)
                for a in subset:
                    remaining.remove(a)
                if any(sum(a) < 2 for a in remaining):
                    continue
                row = {
                    tuple(sorted((*key, *remaining))): F(v)
                    for key, v in relation(subset).items()
                }
                while row:
                    h = max(row)
                    if h not in rows:
                        rows[h] = {j: v / row[h] for j, v in row.items()}
                        break
                    t = row[h]
                    for j, v in rows[h].items():
                        a = row.get(j, 0) - t * v
                        if a:
                            row[j] = a
                        else:
                            row.pop(j, None)
    assert rows.keys() <= set(cols)
    # Multiply the unrestricted weight count by (1-X)(1-Y)(1-Z).
    target = 0
    for d in product(range(2), repeat=3):
        u = tuple(i - j for i, j in zip(w, d))
        if min(u) >= 0:
            target += (-1) ** sum(d) * sum(len(p) <= n for p in partitions(u))
    assert len(cols) - len(rows) == target
    return len(cols), len(rows), target


def ring(n, d):
    out = []
    for i in range(d + 1):
        values = [centered(n, w) for w in monomials(i) if w == tuple(sorted(w))]
        out.append([sum(a) for a in zip(*values)])
    return dict(N=n, columns_rank_quotient=out)


def discriminant():
    z, y, a, b, c, u = s.symbols("z y a b c u")
    r = z**4 - z
    G = (-z / 3, -(z**2), 1 - 4 * z**3)
    A, B, C = map(lambda x: x / r, G)
    assert s.cancel(A * C - B**2 - 1 / (3 * r)) == 0
    assert s.cancel(A.diff(z) * C.diff(z) - B.diff(z) ** 2) == 0
    H = sum(v * w for v, w in zip((a, b, c), G)) + u / 3
    D = s.Poly(s.discriminant(H - y * r, z) / s.discriminant(r, z), y)
    assert D.degree() == 6 and D.LC() == 1
    sample = {a: 1, b: 2, c: 3, u: 0}
    J = s.cancel(H.diff(z) * r - H * r.diff(z)).subs(sample)
    checks = [
        s.discriminant(J, z),
        s.resultant(J, r, z),
        s.discriminant(D.as_expr().subs(sample), y),
    ]
    assert s.degree(J, z) == 6 and all(checks)

    def poly(f):
        return s.Poly(f, a, b, c, u, domain=s.QQ)

    coeff = [poly(D.nth(6 - i)) for i in range(7)]
    moments = [poly(6)]
    for n in range(1, 17):
        p = -sum(
            (coeff[j] * moments[n - j] for j in range(1, min(6, n - 1) + 1)), poly(0)
        )
        if n <= 6:
            p -= n * coeff[n]
        moments.append(p)
        assert p.diff(a).diff(c) - p.diff(b).diff(b) == n * moments[n - 1].diff(u)

    def evaluate_monomial(i, j, k):
        n = i + j + k
        return F(moments[n].nth(i, j, k, 0)) * F(multi((i, j, k)), fac(n))

    # Recover moments independently by expanding powers of s.w+uQ, not by solving a heat equation.
    f = {(1, 0, 0): 1, (0, 1, 0): 2, (0, 0, 1): 3, (1, 0, 1): 4, (0, 2, 0): -4}
    p = {(0, 0, 0): 1}
    for n in range(9):
        val = sum(q * evaluate_monomial(*idx) for idx, q in p.items())
        assert val == moments[n].eval(dict(zip((a, b, c, u), (1, 2, 3, 4))))
        p = convolution(f, p)
    # A second quadratic direction reveals the omitted coefficient.
    vals = [
        sum(comb(n, j) * evaluate_monomial(2 * j, n - j, 0) for j in range(n + 1))
        for n in range(1, 9)
    ]
    missed = dseries(vals)[7]
    assert missed
    return dict(
        critical_discriminant=str(checks[0]),
        resultant=str(checks[1]),
        value_discriminant=str(checks[2]),
        recurrences=16,
        mean=[str(evaluate_monomial(*a) / 6) for a in monomials(1)],
        coefficient_t7_on_w2_plus_w1_squared=str(missed),
    )


if __name__ == "__main__":

    print(
        dumps(
            dict(
                linking=[link(n) for n in range(1, 6)],
                sphere_checks=sum(
                    sphere(a) for n in range(17) for a in monomials(n)
                ).numerator,
                ring=[ring(n, 8) for n in range(1, 6)],
                sextic=discriminant(),
            ),
            indent=2,
        )
    )
