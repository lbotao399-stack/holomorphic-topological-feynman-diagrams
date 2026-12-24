"""Boundary ranks on the positive ideal at the first index of each frame degree.

Use ordinary Taylor inputs z^u with the normalization of equation (3).
Each boundary column is doubled to clear the half in the E,B bracket.
"""

from functools import cache
from itertools import combinations

prime = 1009


@cache
def words(n, m, d, b, start=(0, 1, 0)):
    """Ordered exterior words in (species, index, Taylor exponent)."""
    if n == 0:
        return ((),) if m == d == b == 0 else ()
    if n < b or min(b, d) < 0 or m < n - b:
        return ()
    result = []
    for kind in range(start[0], min(b, 1) + 1):
        if n == 1 and b != kind:
            continue
        for i in [m] if n == 1 else range(1 - kind, m + 1):
            for u in [d] if n == 1 else range(d + 1):
                x = kind, i, u
                if x < start:
                    continue
                for w in words(n - 1, m - i, d - u, b - kind, (kind, i, u + 1)):
                    result.append((x, *w))
    return tuple(result)


def boundary(word):
    col = {}
    for i, j in combinations(range(len(word)), 2):
        if word[i][0]:
            continue
        _, a, u = word[i]
        kind, h, v = word[j]
        coeff = 2 * (a + 1) * v - (2 * (h + 1) - kind) * u
        if not coeff:
            continue
        term = (kind, a + h, u + v - 1)
        rest = word[:i] + word[i + 1 : j] + word[j + 1 :]
        if term in rest:
            continue
        slot = sum(z < term for z in rest)
        row = rest[:slot] + (term,) + rest[slot:]
        col[row] = col.get(row, 0) + (-1) ** (i + j + slot) * coeff
    return {k: v for k, v in col.items() if v}


def rank(cols):
    piv = {}
    for col in cols:
        y = {k: v % prime for k, v in col.items() if v % prime}
        while y:
            j = max(y)
            v = y[j]
            if j not in piv:
                f = pow(v, -1, prime)
                piv[j] = {k: r * f % prime for k, r in y.items()}
                break
            for k, r in piv[j].items():
                c = (y.get(k, 0) - r * v) % prime
                if c:
                    y[k] = c
                else:
                    y.pop(k, None)
    return len(piv)


def check(h, b, d):
    m = 8 + h // 4
    middle = {w: boundary(w) for w in words(3, m, d, b)}

    def incoming():
        for w in words(4, m, d + 1, b):
            col = boundary(w)
            twice = {}
            for t, r in col.items():
                for z, x in middle[t].items():
                    twice[z] = twice.get(z, 0) + x * r
            assert not any(twice.values())
            yield col

    out = rank(middle.values())
    inc = rank(incoming())
    assert out + inc == len(middle)
    print(h, m, b, d, len(middle), out, inc, flush=True)
    words.cache_clear()


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions are required.")
    print("h m b d_z middle outgoing incoming")
    for h in (0, 12, 16):
        for b in range(4):
            for d in sorted({0, 3 - b + h // 2}):
                check(h, b, d)
