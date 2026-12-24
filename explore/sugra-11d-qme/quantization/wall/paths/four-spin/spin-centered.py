"""Exact centered hexagon and raising differential, before finite colour."""

from fractions import Fraction as F
from functools import cache
from itertools import permutations, product
from math import comb, factorial, prod
from random import Random

assert __debug__
E = tuple(range(5))
zero = (0,) * 5
units = tuple(tuple(int(i == j) for j in E) for i in E)


@cache
def ordered_integral(indices):
    def moment(order):
        return F(1, prod(sum(order[:k]) + k for k in range(1, 6)))

    # Repetitions of the same order still represent distinct labels.
    return sum(map(moment, permutations(indices)))


def centered(indices):
    result = F()
    for row in product(*(range(k + 1) for k in indices)):
        w = prod(comb(k, a) for k, a in zip(indices, row, strict=True))
        w *= F(-1, 2) ** (sum(indices) - sum(row))
        result += w * ordered_integral(tuple(sorted(row)))
    return result


def moments():
    n = 0
    for indices in product(range(9), repeat=5):
        if sum(indices) > 8 or list(indices) != sorted(indices):
            continue
        n += 1
        expected = prod(F(0 if k % 2 else 1, 2**k * (k + 1)) for k in indices)
        assert centered(indices) == expected
    print("centered moments through degree eight up to permutation", n)
    print(
        "same and distinct second moments",
        centered((2, 0, 0, 0, 0)),
        centered((1, 1, 0, 0, 0)),
    )


def add(out, key, value):
    out[key] = out.get(key, F()) + value
    if not out[key]:
        del out[key]


def product_sum(*terms):
    out = {}
    for term in terms:
        for k, v in term.items():
            add(out, k, v)
    return out


def multiply(x, y):
    return tuple(i + j for i, j in zip(x, y, strict=True))


@cache
def shifts(alpha):
    rows = []
    for beta in product(*(range(i + 1) for i in alpha)):
        new = tuple(i - b for i, b in zip(alpha, beta, strict=True))
        scale = prod(comb(i, b) for i, b in zip(alpha, beta, strict=True))
        rows.append((beta, new, F(scale, 2 ** sum(beta))))
    return rows


def wedge(out, key, labels, alpha, scale):
    if key in labels:
        return
    sign = (-1) ** sum(lab < key for lab in labels)
    add(out, (tuple(sorted((key, *labels))), alpha), scale * sign)


def differential(expr):
    out = {}
    for (labels, alpha), scale in expr.items():
        for beta, new, w in shifts(alpha):
            if sum(beta) % 2:
                wedge(out, beta, labels, new, 2 * w * scale)
    return out


def operator(expr, i, direction=1):
    out = {}
    for (labels, alpha), scale in expr.items():
        for beta, new, w in shifts(alpha):
            n = sum(beta)
            if n % 2:
                continue
            key = multiply(units[i], beta)
            wedge(out, key, labels, new, w * scale * (direction if n else 1) / (n + 1))
    return out


def transform(expr, direction=1):
    out = {}
    for (labels, alpha), scale in expr.items():
        term = {((), alpha): scale}
        for key in reversed(labels):
            if sum(key) == 1:
                term = operator(term, key.index(1), direction)
            else:
                tmp = {}
                for (slots, p), v in term.items():
                    wedge(tmp, key, slots, p, v)
                term = tmp
        out = product_sum(out, term)
    return out


def homotopy(expr):
    out = {}
    for (labels, alpha), scale in transform(expr, -1).items():
        n = sum(sum(k) == 1 for k in labels) + sum(alpha)
        for j, k in enumerate(labels):
            if sum(k) != 1:
                continue
            key = (labels[:j] + labels[j + 1 :], multiply(alpha, k))
            add(out, key, (-1) ** j * scale / n)
    return transform(out)


def test():
    random = Random(11718)
    for i in range(140):
        old = random.sample(units, random.randrange(2, 6))
        if i % 3 == 1:
            old.append((2, 1, 0, 0, 0))
        row = random.choices(E, k=random.randrange(1, 6))
        alpha = tuple(row.count(j) for j in E)
        source = {(tuple(sorted(old)), alpha): F(1)}
        changed = transform(source)
        assert transform(changed, -1) == source
        d = differential(changed)
        assert not differential(d)
        h = homotopy(changed)
        assert product_sum(differential(h), homotopy(d)) == changed
        for j in E:
            h = operator(h, j)
        assert not h
    print("exact conjugated homotopy and five-operator tests", i + 1)
    n = 0
    for alpha in product(range(12), repeat=5):
        r = sum(alpha)
        if r > 11 or r % 2 == 0:
            continue
        actual = F()
        for j in E:
            if alpha[j]:
                minus = tuple(v - int(k == j) for k, v in enumerate(alpha))
                actual += F(1, 2 ** (r - 1) * r * prod(map(factorial, minus)))
        assert actual == F(2, 2**r * prod(map(factorial, alpha)))
        n += 1
    print("odd translation coefficients through order eleven", n)


moments()
test()
