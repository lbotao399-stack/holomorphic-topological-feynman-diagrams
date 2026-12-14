"""Independent split-variable integration and formal rescaling checks."""

from functools import cache
from hashlib import sha256
from itertools import combinations_with_replacement, permutations, product
from math import comb, factorial
from words import Reducer, Q
import json


def check(condition, detail):
    if not condition:
        raise ArithmeticError(detail)


def words(slots, d):
    for j in range(d + 1):
        yield from combinations_with_replacement(slots, j)


def update(code, data):
    code.update(json.dumps(data, separators=(",", ":")).encode() + b"\n")


def serialize(poly):
    return [[key, str(x)] for key, x in sorted(poly.items())]


def formal(n, H, dipoles, d):
    slots = list(product(range(n * H + 1), range(H)))
    reducers = [
        Reducer(n, H, p, single=s) for p in permutations(dipoles) for s in (False, True)
    ]
    count = free = 0
    code = sha256()
    for word in words(slots, d):
        count += 1
        poly = reducers[0](word)
        check(all(r(word) == poly for r in reducers[1:]), ("Order", word))
        check(
            all(len(k) <= len(word) and not set(k).intersection(dipoles) for k in poly),
            ("Degree", word),
        )
        if not set(word).intersection(dipoles):
            check(poly == {word: Q(1)}, ("Free", word))
            free += 1
        update(code, [word, serialize(poly)])
    check(
        count == comb(d + len(slots), d)
        and free == comb(d + len(slots) - len(dipoles), d),
        "Dimensions",
    )
    return dict(
        n=n,
        H=H,
        dipoles=dipoles,
        degree=d,
        words=count,
        free=free,
        methods=len(reducers),
        sha256=code.hexdigest(),
    )


def simplex(word):
    # Rows for path start, path end and skip. The latter has entries u,v.
    f = factorial
    i, j = word.count((0, 0)), word.count((1, 1))
    r, s = word.count((1, 0)), word.count((0, 1))
    a = r + word.count((2, 0))
    b = s + word.count((2, 1))
    return sum(
        Q(
            (-1) ** (r + s + p + q) * comb(i, p) * comb(j, q) * f(a + p) * f(b + q),
            f(a + b + p + q + 2),
        )
        for p in range(i + 1)
        for q in range(j + 1)
    )


def terms(n, e, a):
    # (sign, x, 1-x, y, 1-y, inherited slot)
    old = (n - 1, a)
    sign = (-1) ** a
    if e == n:
        if a:
            yield (1, 0, 1, 0, 0, None)
        yield (-sign, a, 0, 0, 1, old)
    elif e == 2 * n:
        if a:
            yield (1, 1, 0, 0, 0, None)
        yield (sign, a, 0, 0, 1, old)
    elif e == n - 1:
        yield (sign, a, 0, 1, 0, old)
    else:
        yield (sign, a, 0, 0, 0, (e - int(e > n), a))


def beta(a, b):
    return Q(factorial(a) * factorial(b), factorial(a + b + 1))


@cache
def exact(n, word):
    if n == 1:
        return simplex(word)
    total = Q(0)
    for factors in product(*(terms(n, *entry) for entry in word)):
        c = (-1) ** (n - 1)
        r, s, u, v = n - 1, 0, 1, 0
        old = [(n - 1, 0)]
        for sign, i, j, a, b, slot in factors:
            c *= sign
            r += i
            s += j
            u += a
            v += b
            if slot is not None:
                old.append(slot)
        total += c * beta(r, s) * beta(u, v) * exact(n - 1, tuple(sorted(old)))
    return total


def physical(n, d):
    dipoles = ((0, 0), (n, 1))
    slots = list(product(range(2 * n + 1), range(2)))
    reduce = Reducer(n, 2, dipoles)
    count = hits = 0
    code = sha256()
    for word in words(slots, d):
        if not set(word).intersection(dipoles):
            continue
        count += 1
        poly = reduce(word)
        direct = exact(n, word)
        check(
            direct == sum(c * exact(n, k) for k, c in poly.items()),
            ("Mixed word", n, word),
        )
        hits += int(any(e not in (0, n) for e, a in word))
        update(code, [word, str(direct)])
    return dict(n=n, degree=d, words=count, exterior=hits, sha256=code.hexdigest())


if __name__ == "__main__":
    formal_rows = [
        formal(1, 3, ((0, 0), (1, 1), (2, 2)), 5),
        formal(2, 3, ((0, 2), (5, 0)), 4),
    ]
    examples = [physical(n, 4) for n in range(1, 6)]
    sample = Reducer(4, 3, ((1, 2), (2, 1)))(((1, 2), (2, 1), (5, 0)))
    print(
        json.dumps(
            dict(formal=formal_rows, physical=examples, sample=serialize(sample)),
            sort_keys=True,
            indent=1,
        )
    )
