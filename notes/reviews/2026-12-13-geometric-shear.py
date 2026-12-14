"""Check full classical shear increments in free matrix words with odd signs."""

from collections import defaultdict
from itertools import product
from hashlib import sha256
from math import comb
from flint import nmod_mat
import json


# Normal scalar letters 0..2 are even. The partner letters 3..5 are odd.
# The normalized top letter 6 is even and the constant ghost 7 is odd.
def field():
    yield 0, 7, 1
    for i in range(3):
        yield 1 << i, i, 1
        yield 7 ^ (1 << i), i + 3, (-1) ** (i + 1)
    yield 7, 6, 1


def derivative(l):
    for mask, a, val in field():
        for j, t in enumerate(l):
            bit = 1 << j
            if mask & bit and t:
                yield mask ^ bit, a, val * t * (-1) ** ((mask & (bit - 1)).bit_count())


def product_sign(S, T, odd):
    if S & T:
        return 0
    s = odd * T.bit_count()
    for j in range(3):
        if S & (1 << j):
            s += (T & ((1 << j) - 1)).bit_count()
    return -1 if s % 2 else 1


def increment(l, v, d):
    word = {(1 << j, ()): z for j, z in enumerate(v) if z}
    for k in range(d):
        acc = defaultdict(int)
        for (S, w), val in word.items():
            odd = (1 - S.bit_count()) % 2  # Every derivative of C is even.
            for T, a, z in derivative(l):
                sign = product_sign(S, T, odd)
                if sign:
                    acc[S | T, w + (a,)] += sign * z * val
        word = {k: v for k, v in acc.items() if v}
    return word


def cyclic(l, v, d):
    acc = defaultdict(int)
    for i, z in enumerate(v):
        if not z:
            continue
        for letters in product(range(3), repeat=d):
            c = z
            for j in letters:
                c *= l[j]
            if not c:
                continue
            trace = (3 + i,) + letters
            for k, a in enumerate(trace):
                suffix = trace[k + 1 :] + trace[:k]
                if a >= 3:
                    acc[1 << (a - 3), suffix] += c
                else:
                    # Partner coefficient in C is -epsilon, bracket contributes -.
                    acc[7 ^ (1 << a), suffix] += (-1) ** a * c
    return {k: v for k, v in acc.items() if v}


def test():
    out = []
    H = sha256()
    for d in range(1, 7):
        counts = []
        for l, v in (
            ((1, 2, 3), (3, 3, -3)),
            ((-2, 1, 3), (1, -1, 1)),
            ((1, -2, 0), (2, 1, 3)),
            ((0, 0, 1), (1, 0, 0)),
        ):
            assert sum(x * y for x, y in zip(l, v)) == 0
            lhs = increment(l, v, d)
            assert lhs == cyclic(l, v, d)
            assert all(mask.bit_count() in (1, 2) for mask, w in lhs)
            counts.append(len(lhs))
            H.update(str(sorted(lhs.items())).encode())
        out.append(counts)
    return out, H.hexdigest()


def span(d):
    p = 65537
    rows = []
    for a in range(d + 2):
        for b in range(d + 2 - a):
            monomials = [
                pow(a, i, p) * pow(b, j, p) % p
                for i in range(d + 1)
                for j in range(d - i + 1)
            ]
            for v in ((-a, 1, 0), (-b, 0, 1)):
                rows.append([(k * t) % p for k in v for t in monomials])
    rk = nmod_mat(rows, p).rank()
    assert rk == 3 * comb(d + 2, 2) - comb(d + 1, 2)
    return rk


if __name__ == "__main__":
    counts, digest = test()
    print(
        json.dumps(
            dict(
                nonzero_words=counts,
                sha256=digest,
                ranks_mod_65537=[span(d) for d in range(1, 21)],
            ),
            indent=2,
        )
    )
