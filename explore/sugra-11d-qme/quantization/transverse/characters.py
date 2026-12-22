"""First transverse derivative. Positive letters, both translations and transverse shears."""
from collections import defaultdict
from functools import lru_cache
from itertools import combinations, permutations
from math import comb, isqrt, prod
import numpy as np

# x_i records horizontal momentum coordinates. Exterior coordinates have inverse weights.
DEGREE = 3
DET = 7
LO = -DEGREE
CAP = DET + 3 + DEGREE + 1
SIDE = CAP - LO + 1
PRIMES = (1000000007, 1000000009, 998244353, 469762049)


def zero():
    return np.zeros((SIDE,) * 4, dtype=np.int64)


def series(a, r):
    # Multiply by product_i 1/(1-x_i^r).
    t = a.copy()
    for j in range(4):
        b = t.swapaxes(j, 0)
        for i in range(r, SIDE):
            b[i] += b[i-r]
    return t


def shift(t, a, move, sign):
    terms = tuple(slice(-e, None) if e < 0 else slice(None, -e or None) for e in move)
    dest = tuple(slice(e, None) if e > 0 else slice(None, e or None) for e in move)
    if sign == 1:
        t[dest] += a[terms]
    else:
        t[dest] -= a[terms]


def elementary(t, a, d, r, sign):
    for I in combinations(range(4), d):
        shift(t, a, tuple(r if i in I else 0 for i in range(4)), sign)


def letter(t, a, r, k, h):
    # One r-cycle of letters, each with exterior degree k and transverse degree h.
    all_degrees = series(a, r)
    minimum = max(0, 2-h-k//2)
    for j in range(k+1):
        v = all_degrees
        if minimum > j:
            v = all_degrees - a
            if minimum-j == 2:
                elementary(v, a, 1, r, -1)
        elementary(t, v, k-j, -r, (-1)**((r-1)*k+j))


def multisets(p):
    data = {(0, 0, 0): zero()}
    data[0, 0, 0][(-LO,)*4] = 1
    for n in range(1, 13):
        for k in range(DEGREE+1):
            for h in range(2):
                t = zero()
                for r in range(1, n+1):
                    for j in range(k//r+1):
                        for s in range(h//r+1):
                            a = data.get((n-r, k-r*j, h-r*s))
                            if a is not None:
                                letter(t, a, r, j, s)
                data[n, k, h] = ((t % p) * pow(n, -1, p)) % p
    return data


@lru_cache(None)
def corrections(stage):
    terms = {(0, 0, (0,)*4): 1}

    def multiply(k, h, shift, inverse=False):
        nonlocal terms
        tmp = defaultdict(int)
        for (l, r, e), v in terms.items():
            for t in range(DEGREE+1 if inverse else 2):
                if l+t*k > DEGREE or r+t*h > 1:
                    break
                exp = tuple(x+t*y for x, y in zip(e, shift))
                tmp[l+t*k, r+t*h, exp] += v*(-1)**t
        terms = {i: v for i, v in tmp.items() if v}

    for i in range(4):
        multiply(0, 0, tuple(int(j == i) for j in range(4)))
    multiply(0, 1, (0,)*4)
    if stage >= 1:
        for i in range(4):
            multiply(1, 0, tuple(-int(j == i) for j in range(4)), True)
    if stage >= 2:
        for i in range(4):
            multiply(0, 1, tuple(-int(j == i) for j in range(4)))
    return terms


def replay(p):
    data = multisets(p)

    def weyl(n, k, h, m, exps):
        t = data[n, k, h]
        a = 0
        for perm in permutations(range(4)):
            idx = tuple(m-i+perm[i]-LO-exps[i] for i in range(4))
            if min(idx) < 0:
                continue
            assert max(idx) < SIDE
            sign = (-1)**sum(i > j for l, i in enumerate(perm) for j in perm[l+1:])
            a += sign*int(t[idx])
        return a

    def extract(n, k, h, m, stage):
        return sum(v*weyl(n, k-l, h-r, m, e)
                   for (l, r, e), v in corrections(stage).items()
                   if l <= k and r <= h) % p

    for n, d in ((7, 1), (9, 10), (11, 223)):
        assert extract(n, 0, 0, n-3, 0) == d
    return tuple(tuple(extract(n, n-9, 1, DET, s) for s in range(3))
                 for n in (9, 10, 11, 12))


if __name__ == '__main__':
    for p in PRIMES:
        assert all(p % j for j in range(2, isqrt(p)+1))
    # Prefix sums, local truncations, elementary shifts and Newton recurrence.
    assert 12*8*16*(SIDE**4+5)*max(PRIMES) < 2**63
    assert max(PRIMES)**2 < 2**63
    # Unrestricted ordered marked letters before imposing any equations.
    assert 12*comb(48, 3)*comb(48+31-1, 31) < prod(PRIMES)
    expected = ((208, 208, 75), (11368, 10038, 3838), (219316, 173777, 72090),
                (2219318, 1616261, 715667))
    for p in PRIMES:
        assert replay(p) == expected
    print('primes', *PRIMES)
    print('arity after balance / exterior quotient / transverse shear')
    for n, row in enumerate(expected, 9):
        print(n, *row)
