"""Character-polynomial test on every dimension of the unscaled parallel-path family."""

from collections import Counter
from functools import cache
from hashlib import sha256
from math import factorial, prod
from pathlib import Path
import json
from flint import fmpz_poly as Poly

SMALL = json.loads(
    Path(__file__).with_name("2026-12-13-minimal-words.json").read_bytes()
)


def partitions(n, m=None):
    if n == 0:
        yield ()
    else:
        for a in range(min(m or n, n), 0, -1):
            for tail in partitions(n - a, a):
                yield (a,) + tail


@cache
def character(shape, cycle):
    """Remove a power sum from the alternant coefficient of the shape."""
    if not cycle:
        return int(not shape)
    vals = [a - i - 1 for i, a in enumerate(shape)]
    total = 0
    for i, v in enumerate(vals):
        new = v - cycle[0]
        if new < -len(shape) or new in vals:
            continue
        j = sum(b > new for b in vals) - 1
        smaller = vals[:i] + vals[i + 1 : j + 1] + [new] + vals[j + 1 :]
        assert all(a > b for a, b in zip(smaller, smaller[1:]))
        rest = tuple(t + h for h, t in enumerate(smaller, 1) if t + h)
        total += (-1) ** (j - i) * character(rest, cycle[1:])
    return total


def merge(a, b):
    out = Counter()
    for (u, v, h), m in a.items():
        for (s, t, k), p in b.items():
            out[u + s, v + t, h + k] += m * p
    return out


@cache
def circle(k):
    # Cycles of length one cannot keep a forced diagonal assignment.
    if k == 1:
        return {(1, 0, 0): 1, (1, 1, 0): 1}
    if k == 0:
        return {(0, 0, 0): 2}
    trace = Counter({(0, 0, 0): 1, (1, 0, 0): 1, (1, 1, 0): 1})
    if k == 2:
        prev = trace
    else:
        prev = circle(k - 1)
    res = merge(trace, prev)
    lower = circle(0) if k == 2 else trace if k == 3 else circle(k - 2)
    for (a, b, c), m in lower.items():
        res[a + 1, b + 1, c] -= m
        res[a + 1, b + 1, c + 1] += m
    assert min(res.values()) >= 0
    return +res


@cache
def counts(cycle):
    if not cycle:
        return {(0, 0, 0): 1}
    return merge(circle(cycle[0]), counts(cycle[1:]))


def class_size(cycle):
    return factorial(sum(cycle)) // prod(
        k**m * factorial(m) for k, m in Counter(cycle).items()
    )


def part_test(n):
    H = Poly([2 * n - 2, 1])
    one = Poly([1])
    d = 2 * sum(n // i for i in range(1, n + 1)) - n
    bundle = prod(
        ((H + 2 * i - 2) * (H + 2 * i - 1)) ** (n // i) for i in range(1, n + 1)
    )
    factorials = [prod((H + j for j in range(2 * a)), start=one) for a in range(n + 1)]
    rem = [prod((H + n + j for j in range(a, n)), start=one) for a in range(n + 1)]

    @cache
    def assign(loads):
        """Sum over all ordered fillings of the unassigned positions."""
        if sum(loads) == n:
            v, r = divmod(bundle, prod(factorials[a] for a in loads))
            assert not r
            return v
        total = Poly([])
        for val, m in Counter(loads).items():
            x = list(loads)
            x[x.index(val)] += 1
            total += assign(tuple(sorted(x, reverse=True))) * m
        return total

    @cache
    def record(a, b, c):
        fixes = n - a + b
        assert 2 * c <= fixes <= n
        return (
            assign((2,) * c + (1,) * (fixes - 2 * c) + (0,) * (n - fixes + c))
            * rem[a]
            * (-1) ** (a + b)
        )

    shapes = list(partitions(n))
    polynomials = []
    for cycle in shapes:
        cc = counts(cycle)
        assert sum(cc.values()) == 2 ** cycle.count(1) * 3 ** (n - cycle.count(1))
        r = sum(m * record(*key) for key, m in cc.items())
        assert r[d] == int(1 not in cycle)
        polynomials.append(r * class_size(cycle))
    data = []
    size = 0
    threshold = 0
    degree_tests = 0
    exceptional = []
    for shape in shapes:
        dim = character(shape, (1,) * n)
        size += dim**2
        assert dim > 0
        signs = (-1) ** (n - shape[0])
        row = [character(shape, c) for c in shapes]
        assert sum(z * z * class_size(c) for z, c in zip(row, shapes)) == factorial(n)
        num = sum(q * m for q, m in zip(polynomials, row))
        assert num.degree() == d and all(v % dim == 0 for v in num.coeffs())
        coeffs = [signs * int(v) // dim for v in num.coeffs()]
        test = Poly(coeffs)
        if shape == (2,) + (1,) * (n - 2):
            left = test * (H + n) * (H + n + 1) * (H + 2) * (H + 3) * (H * (H + 1)) ** n
            right = (
                bundle
                * rem[0]
                * (H + 1)
                * ((H + n) * (H + 2) * (H + 3) - n * (n - 2) * H * (H + 1))
            )
            assert left == right
        if min(coeffs) <= 0:
            # Prove positivity on the far ray and test every earlier integer.
            k = 1
            while min(test(Poly([k, 1])).coeffs()) <= 0:
                k *= 2
            threshold = max(threshold, k)
            degree_tests += k
            assert all(test(i) for i in range(k))
            exceptional.append([shape, k])

        data.append((shape, dim, coeffs))
    assert size == factorial(n)
    tested = 0
    prime = SMALL["prime"]
    for item in SMALL["results"]:
        if item["n"] != n:
            continue
        h = item["H"]
        v = h - 2 * n + 2
        sign = (-1) ** (n + n * (n - 1) * h * (h - 1) // 4)
        factor = (
            sign
            * 2 ** (n * n)
            * pow(
                factorial(h - 1) ** (n - 1)
                * factorial(h + n - 1)
                * int(bundle(v))
                * int(rem[0](v)),
                -1,
                prime,
            )
            % prime
        )
        determinant = 1
        for shape, dim, coeffs in data:
            val = int(Poly(coeffs)(v)) * (-1) ** (n - shape[0])
            determinant = determinant * pow(factor * val, dim**2, prime) % prime
        assert determinant == item["det"]
        tested += 1
    assign.cache_clear()
    record.cache_clear()
    character.cache_clear()
    return dict(
        n=n,
        checked_determinants=tested,
        shifts=exceptional,
        threshold=threshold,
        tested_integer_points=degree_tests,
        partitions=len(shapes),
        degree=d,
        coefficients=len(shapes) * (d + 1),
        sha256=sha256(json.dumps(data, separators=(",", ":")).encode()).hexdigest(),
    )


if __name__ == "__main__":
    print(json.dumps([part_test(n) for n in range(2, 21)], indent=1, sort_keys=True))
