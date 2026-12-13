"""Integrate the terminal sectors of a completed seven-vertex period."""

from collections import Counter, defaultdict
from functools import cache
from itertools import product, groupby
from math import factorial, prod
from pathlib import Path
from flint import fmpq as Q
import sys

import endpoint_ext
from blocks import check, perm, pairs

ep = endpoint_ext.prior
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "cores"))
import wheel as wheel_periods


@cache
def pure(t):
    """Expand an overdetermined triangle as a Laurent polynomial when one charge is nonpositive."""
    x, y, w, f = t
    if min(t) > 0:
        return [(t, 0, 0, Q(1))]
    if f <= 0:
        p, a, b, d = ep.star.star(8, x, y, w)
        check(d == 0, "Rational triangle pole")
        result = []
        for (u, v, i, j, m), r in p.terms():
            check(i == j == m == 0, "Rational triangle terms")
            result.append(((0, 0, 0, 0), a - int(u), b - int(v), r))
        return result
    if x <= 0:
        return [(p, w - a - b, b, r) for p, a, b, r in pure((f, y, w, x))]
    if y <= 0:
        return [(p, a, w - a - b, r) for p, a, b, r in pure((x, f, w, y))]
    if w <= 0:
        return [
            (p, b + x + w - 8, a + y + w - 8, r) for p, a, b, r in pure((x, y, f, w))
        ]
    raise ValueError


def decompose(z):
    """Send a vacant slot to the final variable, keeping the other three as fixed anchors."""
    a, b, c, d, h = z
    if 0 not in a:
        a, b = b, a
    v = a.index(0)
    check(h > 0 and a[v] == 0 and b[v] > 0, "Missing endpoint")
    x, y, r = tuple(i for i in range(4) if i != v)
    edges = {p: t for p, t in zip(pairs, d)}
    ax, ay = edges[tuple(sorted((v, x)))], edges[tuple(sorted((v, y)))]
    for t, p, q, w in pure((a[x], a[y], h, a[r])):
        left = (*t[:3], b[x] + p, b[y] + q)
        for u, l, m, s in pure((c[x], c[y], c[v], c[r])):
            right = (*u[:3], ax + l, ay + m)
            check(ep.admissible(left, right, b[v]), (z, left, right, b[v]))
            yield (b[v], left, right), s * w


def kind(z):
    a, b, c, d, h = z
    if h == 0:
        return "prod"
    if any(x == y == 0 for x, y in zip(a, b)):
        return "2pt"
    return "path"


A, B, D = ep.star.A, ep.star.B, ep.star.D
zero = ep.star.ctx.constant(0)


def gamma(n):
    return factorial(n - 1)


def bubble(a, b):
    check(0 < a < 8 and 0 < b < 8 and a + b > 8, (a, b))
    return Q(
        gamma(8 - a) * gamma(8 - b) * gamma(a + b - 8),
        gamma(a) * gamma(b) * gamma(16 - a - b),
    )


@cache
def sunset(a, b, h):
    """Fixed two-point integral. Choose a positive K4 completion, else a bubble."""
    check(sum(a) == sum(b) == 16 - h, "Two-point weight")
    if h <= 0:
        raise ValueError(("internal power", h))
    for r in range(3):
        i, j = tuple(x for x in range(3) if x != r)
        if min(a[i], a[j], b[i], b[j]) <= 0:
            continue
        fixed = a[r] + b[r] + h - 8
        if not 0 < fixed < 8:
            continue
        spoke = fixed, a[i], b[i]
        rim = a[j], h, b[j]
        w = wheel_periods.integrate([8 - x for x in spoke], [8 - x for x in rim], 8)
        k = Q(gamma(8), prod(gamma(j) for j in spoke + rim))
        return {deg: k * Q(v.numerator, v.denominator) for deg, v in w.items()}
    for x, y in ((a, b), (b, a)):
        for r in range(3):
            if x[r] > 0:
                continue
            i, j = tuple(t for t in range(3) if t != r)
            if min(x[i], x[j], y[i], y[j]) <= 0:
                continue
            result = Q(0)
            for t, m, n, v in pure((x[i], x[j], h, x[r])):
                check(t == (0, 0, 0, 0), "Non-rational two-point branch")
                result += v * bubble(y[i] + m, y[j] + n)
            return {0: result}
    raise ArithmeticError((a, b, h))


def twice(z):
    a, b, c, d, h = z
    v = next(i for i in range(4) if a[i] == b[i] == 0)
    rest = tuple(t for t in range(4) if t != v)
    edges = dict(zip(pairs, d))
    ac = perm(c, rest)
    bc = tuple(edges[tuple(sorted((v, x)))] for x in rest)
    return sunset(perm(a, rest), perm(b, rest), h), sunset(ac, bc, c[v])


class Total:
    def __init__(self):
        self.direct = Counter()
        self.groups = defaultdict(Counter)
        self.paths = Counter()
        self.census = Counter()

    def add(self, z, w):
        val = kind(z)
        self.census[val] += 1
        a, b, c, d, h = z
        if val == "2pt":
            l, r = twice(z)
            for u, v in l.items():
                for i, j in r.items():
                    label = "*".join("z%d" % k for k in sorted([u, i]) if k) or "1"
                    self.direct[label] += w * v * j / gamma(8)
        elif val == "prod":
            # The chosen visible anchors are 0,1,z with fourth at infinity.
            self.groups[tuple(sorted((a, b, c)))][d[1], d[3]] += w
        else:
            for (g, left, right), f in decompose(z):
                if right[2]:
                    self.paths[g, left, right] += w * f
                else:
                    # Integrate the pure endpoint after choosing two positive direct orders.
                    order = next(
                        t
                        for t in ep.PERMUTATIONS
                        if min(ep.permute(right, g, t)[3:]) > 0
                    )
                    u, v, x, i, j = ep.permute(left, g, order)
                    _, _, _, r, s = ep.permute(right, g, order)
                    tags = [(r, s, g, 16 - r - s - g)]
                    if x:
                        tags.append((u, v, x, 16 - u - v - x))
                    self.groups[tuple(sorted(tags))][i, j] += w * f

    def plane(self, denominator):
        """Evaluate the sum by nested multiplication at each shared triangle prefix."""
        grouped = defaultdict(Counter)
        for ts, bins in self.groups.items():
            if all(min(t) > 0 for t in ts):
                grouped[ts] = bins if len(ts) == 3 else bins.copy()
        for ts, bins in self.groups.items():
            good = tuple(t for t in ts if min(t) > 0)
            if len(good) == len(ts):
                continue
            for tup in product(*(pure(t) for t in ts if min(t) <= 0)):
                m = sum(g[1] for g in tup)
                n = sum(g[2] for g in tup)
                v = prod(g[3] for g in tup)
                for (i, j), w in bins.items():
                    if w:
                        grouped[good][i + m, j + n] += v * w
        if not grouped:
            return []
        common = max(len(k) for k in grouped) * 6

        @cache
        def shape(t):
            r = ep.star.star(8, *t[:3])
            if r.d > 6:
                raise ArithmeticError(("triangle", t))
            return r.p * D ** (6 - r.d), r.a, r.b

        def expand(tags, level, a, b):
            ans = zero
            if not level:
                (ts,) = tags
                bins = grouped[ts]
                poly = {
                    (7 - a - i, 7 - b - j, 0, 0, 0): w
                    for (i, j), w in bins.items()
                    if w
                }
                if any(min(m) < 0 for m in poly):
                    raise ArithmeticError((ts, a, b, bins))
                return ep.star.ctx.from_dict(poly)
            for t, sub in groupby(tags, key=lambda ts: ts[-level]):
                p, u, v = shape(t)
                ans += p * expand(sub, level - 1, a + u, b + v)
            return ans

        result = zero
        for k, ls in groupby(sorted(grouped, key=lambda t: (len(t), t)), key=len):
            result += D ** (common - 6 * k) * expand(ls, k, 0, 0)
        rows = []
        for (i, j, x, y, k), v in result.terms():
            m = int(i) - 7
            n = int(j) - 7
            k = int(k)
            rows.append(
                [
                    m,
                    n,
                    m,
                    n,
                    2 * common + k - 14,
                    k,
                    int(x),
                    int(y),
                    "",
                    str(-v / (factorial(14) * denominator)),
                ]
            )
        return rows
