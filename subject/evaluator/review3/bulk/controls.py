"""Independent rational controls. Only the Python standard library is used."""

from collections import Counter
from fractions import Fraction as F
from functools import cache, lru_cache
from itertools import combinations, permutations, product
from math import comb, factorial, prod


def pi():
    # pi = 6 asin(1/2). The ratio after any term is below 1/4.
    def term(j):
        return F(3 * comb(2 * j, j), (2 * j + 1) * 16**j)

    lo = sum(term(j) for j in range(90))
    return lo, lo + F(4, 3) * term(90)


def bigon(eps, lower, k):
    # -4k int_lower^sqrt(eps/2) exp(-k^2(eps-u^2)) du.
    assert eps == 2 and k > 0 and eps * k**2 <= 1 and 0 <= lower <= 1
    sums = [F(0)]
    for j in range(17):
        moment = sum(
            comb(j, i)
            * eps ** (j - i)
            * (-1) ** i
            * (1 - lower ** (2 * i + 1))
            / (2 * i + 1)
            for i in range(j + 1)
        )
        sums.append(sums[-1] - 4 * k * (-k * k) ** j * moment / factorial(j))
    return sums[-1], sums[-2]


def polygon(lam, word):
    # On t_0+...+t_H=1, the current is the particular flow minus its average.
    h = len(lam)
    particular = [
        [sum(row[i] for row in lam[: j + 1]) for i in range(h)] for j in range(h)
    ]
    determinant = det_inverse(particular)[0]
    particular.append([0] * h)
    value = F(0)
    for assignment in product(range(h + 1), repeat=len(word)):
        term = prod(
            particular[e][i] - particular[j][i]
            for (e, i), j in zip(word, assignment, strict=True)
        )
        value += term * prod(factorial(m) for m in Counter(assignment).values())
    return (-1) ** h * determinant * value / factorial(h + len(word))


def theta(lam, word):
    # Directions of the two length-two chains are 0 -> 1,2 -> 3.
    # Polynomial variables are x, y, w0, w1, w2 (two path fractions and conductances).
    source, left, right = lam
    h = len(source)
    zero = (0,) * 5

    def unit(i):
        return tuple(int(j == i) for j in range(5))

    def multiply(poly, linear):
        result = Counter()
        for u, v in product(poly, linear):
            result[tuple(i + j for i, j in zip(u, v, strict=True))] += (
                poly[u] * linear[v]
            )
        return result

    total = [
        {zero: c, unit(0): a, unit(1): b}
        for c, a, b in zip(source, left, right, strict=True)
    ]
    if h == 1:
        poly = {zero: -left[0] * right[0] * F(1, 2)}
        initial = (F(1, 2), F(1, 2), F(3, 2))
        mass = F(2, 3)  # coefficient of pi
    else:

        def determinant(v):
            return {
                key: total[0][key] * v[1] - total[1][key] * v[0] for key in total[0]
            }

        assert h == 2
        poly = multiply(multiply({unit(4): -1}, determinant(left)), determinant(right))
        initial, mass = (1, 1, 1), F(1, 2)
    for edge, i in word:
        path = edge // 2
        factor = multiply(total[i], {unit(2 + path): 1})
        if path < 2:
            s = (left, right)[path][i]
            factor[unit(path)] -= s
            factor[zero] += s * (edge % 2)
        poly = multiply(poly, factor)

    def rising(base, n):
        return prod(base + k for k in range(n))

    answer = F(0)
    for (x, y, *powers), c in poly.items():
        moment = prod(rising(b, j) for b, j in zip(initial, powers, strict=True))
        answer += (
            mass * c * moment / (rising(sum(initial), sum(powers)) * (x + 1) * (y + 1))
        )
    return answer


def det_inverse(matrix):
    # Augmented rational row elimination. Return determinant first.
    n = len(matrix)
    a = [
        list(map(F, row)) + [F(i == j) for j in range(n)]
        for i, row in enumerate(matrix)
    ]
    d = F(1)
    for j in range(n):
        pivot = next((k for k in range(j, n) if a[k][j]), None)
        if pivot is None:
            return F(0), None
        if pivot != j:
            d = -d
            a[pivot], a[j] = a[j], a[pivot]
        scale = a[j][j]
        d *= scale
        a[j] = [t / scale for t in a[j]]
        for k in range(n):
            if k != j and a[k][j]:
                a[k] = [v - a[k][j] * w for v, w in zip(a[k], a[j], strict=True)]
    return d, [row[n:] for row in a]


def loops(edges, selected):
    labels = list(range(max(max(edge) for edge in edges) + 1))
    n = 0
    for e in selected:
        u, v = edges[e]
        left, right = labels[u], labels[v]
        if left == right:
            n += 1
        else:
            labels = [left if k == right else k for k in labels]
    return n


@lru_cache(maxsize=32)
def network(edges):
    # Pick the last possible tree, reverse the cotree order, orient by a full determinant.
    nv = max(max(edge) for edge in edges)
    n = len(edges) - nv
    indices = range(len(edges))
    b = [[int(i == u) - int(i == v) for i in range(nv)] for u, v in edges]
    tree = next(s for s in combinations(reversed(indices), nv) if not loops(edges, s))
    inv = det_inverse([b[e] for e in tree])[1]
    cycles = []
    for e in reversed(indices):
        if e in tree:
            continue
        row = [F(j == e) for j in indices]
        for j, k in enumerate(tree):
            row[k] = -sum(b[e][i] * inv[i][j] for i in range(nv))
        cycles.append(row)
    assert len(cycles) == n
    d = det_inverse(list(zip(*b, strict=True)) + cycles)[0]
    assert d
    if d < 0:
        cycles[-1] = [-v for v in cycles[-1]]
    return b, cycles


def wedge(left, right):
    out = Counter()
    for u, x in left.items():
        for v, y in right.items():
            if x and y and set(u).isdisjoint(v):
                sign = (-1) ** sum(i > j for i in u for j in v)
                out[tuple(sorted(u + v))] += sign * x * y
    return {key: v for key, v in out.items() if v}


def direct(edges, t, lam, momenta, word, stripped=False):
    # Rooted Green function in position space. Omit the first dx slot.
    b, cycles = network(tuple(edges))
    vertices = range(len(b[0]))
    slots = range(len(edges))
    free = range(1, len(edges))
    t = list(map(F, t))
    lap = [
        [sum(b[e][i] * b[e][j] / t[e] for e in slots) for j in vertices]
        for i in vertices
    ]
    d, green = det_inverse(lap)
    u = d * prod(t)
    response = [
        [sum(b[e][j] * green[j][i] for j in vertices) / t[e] for i in vertices]
        for e in slots
    ]
    cov = [
        [sum(response[e][i] * b[f][i] for i in vertices) / (2 * t[f]) for f in slots]
        for e in slots
    ]

    def currents(src):
        return [
            [sum(response[e][i] * row[i] for i in vertices) for e in slots]
            for row in zip(*src, strict=True)
        ]

    hol, real = currents(lam), currents(momenta)
    energy = sum(t[e] * y[e] ** 2 for y in real for e in slots)
    form = {(): F(1)}
    for w in real:

        @cache
        def gaussian(rows, w=w):
            if not rows:
                return {(): F(1)}
            row = cycles[rows[0]]
            first = {(e,): row[e] * w[e] for e in free}
            result = Counter(wedge(first, gaussian(rows[1:])))
            for j in range(1, len(rows)):
                second = cycles[rows[j]]
                pairs = {
                    (e, f): (row[e] * second[f] - row[f] * second[e]) * cov[e][f]
                    for e, f in combinations(free, 2)
                }
                sub = gaussian(rows[1:j] + rows[j + 1 :])
                sign = (-1) ** (j + int(not stripped))
                for k, v in wedge(pairs, sub).items():
                    result[k] += sign * v
            return result

        form = wedge(form, gaussian(tuple(range(len(cycles)))))
        gaussian.cache_clear()
    for y in hol:
        for row in cycles:
            form = wedge(form, {(e,): row[e] * y[e] for e in free})
    value = form.get(tuple(free), F(0)) * prod(hol[i][e] for e, i in word) / t[0]
    return value, u, energy


def converges(edges, q, powers):
    n = loops(edges, range(len(edges)))
    return sum(powers) == n * q and all(
        sum(powers[i] for i in group) > q * loops(edges, group)
        for k in range(1, len(edges))
        for group in combinations(range(len(edges)), k)
    )


def coefficients(edges, q, powers, pivot, scales, level):
    # Compute direct binomial moments by expanding every choice of a monomial.
    all_edges = set(range(len(edges)))
    n = loops(edges, all_edges)
    cuts = [
        all_edges - set(tree)
        for tree in combinations(range(len(edges)), len(edges) - n)
        if not loops(edges, tree)
    ]
    a = powers[pivot]
    b = q - a

    def rising(base, size):
        return prod(base + k for k in range(size))

    def factorial_scale(v, p):
        from math import isqrt

        root = F(isqrt(v.numerator), isqrt(v.denominator))
        if p.denominator == 2:
            assert root * root == v
            return root ** (-int(2 * p))
        return v ** (-int(p))

    outside = F(factorial(a - 1), 1) / rising(b, a)
    outside *= factorial_scale(scales[0], a) * factorial_scale(scales[1], b)
    out = [F(0)] * (level + 1)
    for order in permutations(sorted(all_edges - {pivot})):
        groups = [set(order[:k]) for k in range(1, len(order))]
        terms = [[], []]
        s = [sum(powers[i] for i in group) for group in groups]
        for index, pole in enumerate((a, b)):
            family = [cut for cut in cuts if (pivot in cut) == (index == 0)]
            exps = [[len(group & cut) for group in groups] for cut in family]
            minima = list(map(min, zip(*exps, strict=True)))
            s = [t - pole * z for t, z in zip(s, minima, strict=True)]
            support = Counter({(0,) * len(groups): F(1)})
            for exp in exps:
                support[tuple(t - z for t, z in zip(exp, minima, strict=True))] -= (
                    1 / scales[index]
                )
            terms[index] = [(t, v) for t, v in support.items() if v]
        assert all(x > 0 for x in s)
        for k in range(level + 1):
            for i in range(k + 1):
                factor = (
                    outside
                    * rising(a, i)
                    * rising(b, k - i)
                    / (factorial(i) * factorial(k - i))
                )
                for choice in product(*([terms[0]] * i + [terms[1]] * (k - i))):
                    denom = prod(
                        t + sum(p[j] for p, _ in choice) for j, t in enumerate(s)
                    )
                    out[k] += factor * prod(v for _, v in choice) / denom
    return tuple(out)


def accelerate(terms, r, q):
    # Truncated formal composition via Horner, starting with the highest coefficient.
    h = int(2 * q)
    length = len(terms)

    def multiply(a, b):
        return [sum(a[i] * b[j - i] for i in range(j + 1)) for j in range(length)]

    sub = [F(0)] + [(1 + r) ** 2 * j * (-r) ** (j - 1) for j in range(1, length)]
    prefactor = [(1 + r) ** h * comb(h + j - 1, j) * (-r) ** j for j in range(length)]
    poly = [F(0)] * length
    for c in reversed(terms):
        poly = multiply(sub, poly)
        poly[0] += c
    return tuple(multiply(poly, prefactor))
