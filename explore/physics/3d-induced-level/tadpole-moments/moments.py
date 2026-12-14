"""Exact normalized moments on all root spokes of the three-dimensional tadpole."""
from collections import Counter
from functools import cache
from itertools import combinations_with_replacement, product
from math import factorial, prod
from pathlib import Path
import json
import runpy

from flint import fmpq as Q, fmpq_poly as P

X = P([0, 1])
HALF = Q(1, 2)


def rise(z, r):
    return prod((z + i for i in range(r)), start=Q(1))


@cache
def weights(offsets):
    # Partial fractions of the two products in opposite Fourier directions.
    return {i: Q(1, prod(j - i for j in offsets if j != i)) for i in offsets}


@cache
def numerators(N):
    den = prod(2 * X + i + 1 for i in range(2 * N + 1))
    return [den // (2 * X + i + 1) for i in range(2 * N + 1)]


def poles(ds, steps):
    n, d = len(ds), len(steps)
    N = n + d
    mu = (n + 1) * HALF
    left = steps.count(-1)
    heights = [left]
    for step in steps:
        heights.append(heights[-1] + step)
    assert min(heights) >= 0 and heights[-1] == d - left
    offsets = [0]
    for i in ds:
        offsets.append(offsets[-1] + i)
    a = tuple(i + 2 * steps[:t].count(1) for i, t in enumerate(offsets))
    b = tuple(n - i + 2 * steps[t:].count(-1) for i, t in enumerate(offsets))
    coeff = Counter()
    for i, p in weights(a).items():
        for j, q in weights(b).items():
            coeff[i + j] += p * q
    # Remove all integer poles at once via (m+1)_{n+d}.
    num = sum(v * numerators(N)[i] for i, v in coeff.items())
    assert num.degree() <= 2 * d
    num *= rise(mu, left) * rise(mu, d - left)
    num /= 2 ** (2 * N + 1) * factorial(N)
    order = Counter(range(N + 1))
    if d:
        order.update(n // 2 + j for j in heights[1:-1])
    else:
        num *= X + mu
    den = prod((X + i + HALF) ** k for i, k in order.items())
    assert num.degree() <= den.degree() - n
    # Local Taylor divisions at m = -1/2-i, highest pole first.
    out = Counter()
    for i, v in order.items():
        t = X - i - HALF
        p = num(t)
        q = (den // (X + i + HALF) ** v)(t)
        for k in range(v):
            out[i, v-k] = (p[k] - sum(out[i, v-j] * q[k-j] for j in range(k))) / q[0]
    return out


@cache
def harmonic(i, k):
    return sum((HALF + j) ** (-k) for j in range(i))


@cache
def scalar(ds):
    d = sum(ds)
    terms = Counter()
    for steps in product((-1, 1), repeat=d):
        shift = steps.count(-1)
        for (i, k), c in poles(ds, steps).items():
            terms[i - shift, k] += c
    assert all(k == 1 or not c for (i, k), c in terms.items())
    assert not sum(terms.values())
    # Common lower limit m+shift=d, finite prefixes evaluated at original m>=0.
    value = -sum(c * harmonic(i+d, k) for (i, k), c in terms.items() if c)
    for steps in product((-1, 1), repeat=d):
        count = steps.count(1)
        if count:
            value += sum(c * (harmonic(i+count, k) - harmonic(i, k))
                         for (i, k), c in poles(ds, steps).items())
    return value


@cache
def normalized(ds):
    """Mean of the product of spoke currents to powers ds in order 1,...,n."""
    n, d = len(ds), sum(ds)
    assert n >= 2 and not n % 2 and all(int(x) == x >= 0 for x in ds)
    factor = prod(rise(3 * HALF, i) for i in ds) / rise(n + HALF, d)
    value = factor * scalar(ds) / scalar((0,) * n)
    assert 0 < value <= 1
    return value


def sweep(n, bound):
    counts = []
    for d in range(bound, -1, -1):
        total = 0
        moment = Q(0)
        for indices in combinations_with_replacement(range(n), d):
            ds = tuple(indices.count(i) for i in range(n))
            p = normalized(ds)
            assert p == normalized(ds[::-1])
            if d < bound:
                assert p == sum(normalized(tuple(c + int(i == j) for i, c in enumerate(ds)))
                                for j in range(n))
            if d == 1:
                j = indices[0] + 1
                assert p == Q(3, 2*n+1) * (1-Q(2*(n-1)*j*(n+1-j), n*(n+1)*(n+2)))
            moment += p * factorial(d) / prod(factorial(v) for v in ds)
            total += 1
        assert moment == 1
        counts.append(total)
    return [n, *reversed(counts)]


def compare():
    root = Path(__file__).resolve().parents[4]
    src = root / "explore/taxonomy/higher-order-completion/tadpole_moments.json"
    archive = json.loads(src.read_text())
    spokes = [i for i, edge in enumerate(archive["edges"]) if edge[1] == 5]
    controls = [0, 0]
    for row in archive["moments"]:
        if set(row["edges"]) <= set(spokes):
            ds = tuple(row["edges"].count(j) for j in spokes)
            assert normalized(ds) == 630 * Q(row["value"]["sqrtpi^4"])
            controls[1] += 1
    tad = runpy.run_path(str(root / "notes/reviews/2026-12-13-d4lift.py"))["tad"]
    for i in range(9):
        for j in range(9-i):
            v = 3*tad(i,j)
            assert normalized((i,j)) == Q(v.numerator, v.denominator)
            controls[0] += 1
    return controls


def check():
    counts = [sweep(n,d) for n,d in ((2,8), (4,5), (6,4), (8,3), (10,2), (16,2))]
    examples = [(2,2,0,0), (1,1,1,1), (1,2,3,0), (1,)*6, (1,)*8, (1,2,0,0,1,0,2,0,0,1),
                (2,1,1,2)+(0,)*12]
    return dict(archive=compare(), degrees=counts,
                examples=[(ds, str(normalized(ds))) for ds in examples])


if __name__ == "__main__":
    print(json.dumps(check(), indent=2))
