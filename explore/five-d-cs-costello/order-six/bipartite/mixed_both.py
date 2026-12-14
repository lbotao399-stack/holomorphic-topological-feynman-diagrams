"""Mixed rings with double poles of both parities. Inputs b and c are doubled."""

from collections import Counter
from fractions import Fraction as F
from itertools import product, combinations_with_replacement
import json
from math import factorial, comb
from flint import fmpz_mat, fmpq_mat, fmpq as Q

import mixed_rings as ring
from one import poles, add, tidy
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "unaligned"))
from one_beta import L, rows, words, conj, expand, sub

sys.path.pop(0)


def gamma(n):
    """Gamma(n/2) divided by sqrt(pi) for odd n."""
    if n % 2 == 0:
        assert n > 0
        return F(factorial(n // 2 - 1))
    v = F(1)
    while n > 1:
        n -= 2
        v *= F(n, 2)
    while n < 1:
        v *= F(2, n)
        n += 2
    return v


def lists(d, b, c):
    assert d >= 3 and d % 2 and len(b) == len(c) >= 3 and c[-1] == 0
    f = b[-1]
    assert 0 < f < d and not f % 2
    assert all(z < d and z % 2 and a % 2 for z, a in zip(b[:-1], c[:-1]))
    assert all(abs(c[i] - c[j]) < b[i] + b[j] for i in range(len(b)) for j in range(i))
    A = tuple(
        sorted(
            (f - z + a) // 2 - 2 * i
            for z, a in zip(b[:-1], c[:-1])
            for i in range((d - z) // 2)
        )
    )
    assert 2 * len(A) > f and max(Counter(A).values()) <= 2
    h = d - f
    B = tuple(2 - h - r for r in reversed(A))
    return h, A, B


def residue(d, h, A, B):
    """Independent direct coefficient of the extra real weight-four value."""

    def mu(r):
        if r + h <= 0:
            return F(0)
        return 4 * gamma(h) * gamma(r) / gamma(h + r)

    def endpoint(power):
        assert power >= 1 and power % 2 and 3 - 2 * d + power <= h - d
        t = (power - 1) // 2
        return sum(F((-1) ** j * comb(t, j), 4 - 2 * d + 2 * j) for j in range(t + 1))

    f = d - h
    v = F(0)
    for r, i, x in poles(A):
        if i != 2 or not r % 2 or not mu(r):
            continue
        for u, j, y in poles(B):
            if j == 2 and u % 2 and mu(u):
                v -= (
                    4
                    * x
                    * y
                    * mu(r)
                    * mu(u)
                    * (endpoint(f - 1 - r - u) + endpoint(f + 1 - r - u))
                )
    return v


def value(d, b, c):
    """Coefficients after extracting pi^(-(len(b)-1)/2), including the gamma factors."""
    h, A, B = lists(d, b, c)
    v = Counter()
    for r, i, x in poles(A):
        for u, j, y in poles(B):
            add(v, ring.product(d, h, r, i, u, j), x * y)
    v = Counter(dict(tidy(v)))
    assert not set(v) - set(
        (
            "",
            "xx",
            "tc",
            "cc",
            "lcc",
            "lxx",
            "xtx",
            "sxtc",
            "sctx",
            "stcx",
            "stxc",
            "lxtx",
            "ltxx",
            "lctc",
            "ltcc",
        )
    )
    assert v["tc"] == -v["cc"]
    assert v["lcc"] == -v["lxx"] == 2 * v["xtx"]
    assert v["sxtc"] == v["sctx"] and 2 * v["sxtc"] == v["stcx"] == v["stxc"]
    assert v["lxtx"] == v["lctc"] and 2 * v["lxtx"] == v["ltxx"] == v["ltcc"]
    assert v["lxtx"] == residue(d, h, A, B)
    vals = (
        v[""],
        v["xx"] * F(1, 8) - v["tc"] * F(1, 24),
        v["lcc"] * F(21, 16),
        v["sxtc"],
        v["lxtx"],
    )
    fac = gamma(d) / gamma(h) ** 2
    for t in b:
        fac *= gamma(d - t) / gamma(t)
    return tuple(fac * x for x in vals)


def real_check():
    basis = {w: i for i, w in enumerate(w for w in words(4) if w <= conj(w))}

    def vector(row):
        v = [0] * len(basis)
        for word, n in row.items():
            if n:
                v[basis[min(word, conj(word))]] += n
        return v

    eqs = list(map(vector, rows(4)))
    assert len(eqs) == 456
    reflection = {
        "z": {"0": 1, "2": -1},
        "0": {"z": 1, "2": 1},
        "2": {"2": 1},
        "1": {"3": -1, "2": 1},
        "3": {"1": -1, "2": 1},
    }
    for word in basis:
        v = Counter({word: 1})
        sub(v, expand(word[::-1], reflection))
        eqs.append(vector(v))
    # 4 L - 9 J(zzz0) + 12 J(2222) - 12 J((z+2)^3 2).
    target = Counter({"zzz0": -9, "2222": 12})
    for w in product("z2", repeat=3):
        target["".join(w) + "2"] -= 12
    letters = {**L, "l": {"z": 1, "1": 1, "3": 1}}
    # Each x dropped -i in the alphabet, so the pairs of x give a minus.
    for w, k in [("lxtx", -4), ("lctc", 4), ("ltxx", -8), ("ltcc", 8)]:
        sub(target, expand(w, letters), -k)
    assert len(basis) == 218 and len(eqs) == 674
    rank = fmpz_mat(eqs).rank()
    augmented = fmpz_mat(eqs + [vector(target)]).rank()
    assert rank == augmented == 208
    return dict(words=len(basis), equations=len(eqs), rank=rank, augmented=augmented)


def matrix(vecs):
    return fmpq_mat([[Q(v.numerator, v.denominator) for v in row] for row in vecs])


def tests():
    # Every unordered set of the four odd edges and their tilts, in dimension five.
    # Canonicalize the two pole lists by global tilt reversal, keeping the
    # original gamma normalization for each witness.
    all_rows = []
    vecs = []
    seen = set()
    counts = Counter()
    for f in (2, 4):
        pairs = [(u, v) for u in range(3, -f, -2) for v in range(-u - f + 2, u + f, 2)]
        for seq in combinations_with_replacement(pairs, 4):
            b, c = zip(*seq)
            b += (f,)
            c += (0,)
            if not all(
                abs(c[i] - c[j]) < b[i] + b[j] for i in range(5) for j in range(i)
            ):
                continue
            seq_A = Counter(
                (f - z + a) // 2 - 2 * i for z, a in seq for i in range((5 - z) // 2)
            )
            if (
                max(seq_A.values()) > 2
                or len({u % 2 for u, j in seq_A.items() if j == 2}) < 2
            ):
                continue
            h, A, B = lists(5, b, c)
            counts["unordered"] += 1
            counts["signed"] += int(min(b) < 0)
            counts["upper_power_subtractions"] += int(max(A) + max(B) >= f)
            seen.add((h, *sorted((A, B))))
            v = value(5, b, c)
            assert v == value(5, b, tuple(-x for x in c))
            if len(vecs) < 5 and matrix(vecs + [v]).rank() > len(vecs):
                vecs.append(v)
                all_rows.append(dict(b=b, c=c, coefficients=list(map(str, v))))
    assert len(vecs) == 5
    det = matrix(vecs).det()
    assert det
    counts["distinct_reversed_pole_pairs"] = len(seen)
    signed = []
    for d in (7, 9, 13):
        b = (-1, d - 2, d - 2, d - 2, 4)
        c = (-1, 4 - d, 6 - d, 6 - d, 0)
        h, A, B = lists(d, b, c)
        assert max(A) + max(B) > b[-1]
        assert len({u % 2 for u, j in Counter(A).items() if j == 2}) == 2
        v = value(d, b, c)
        assert v[-1] and v == value(d, b, tuple(-x for x in c))
        signed.append(dict(d=d, b=b, c=c, coefficients=list(map(str, v))))
    return dict(
        weight_four=real_check(),
        signed=signed,
        dimension_five=counts,
        witnesses=all_rows,
        determinant=str(det),
    )


if __name__ == "__main__":
    print(json.dumps(tests(), indent=2))
