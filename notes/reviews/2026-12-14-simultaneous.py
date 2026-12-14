"""Independent integer checks of the exterior and series-coefficient tests."""

import json
from itertools import combinations
from math import factorial as f, comb as c
from hashlib import sha256


def direct(a, b, u, v):
    # [x^j] of (8) multiplied by (a+b+j-1)!.
    return [
        sum(
            (-1) ** i * c(u, i) * c(v, j - i) * f(b + i - 1) * f(a + j - i - 1)
            for i in range(j + 1)
        )
        for j in range(u + v + 1)
    ]


def fast(a, b, u, v):
    if u >= a:
        if v >= b:
            return False
        a, b, u, v = b, a, v, u
    if b == 1:
        return True
    for k in range(1, min(u + v, u + b - 1) + 1):
        # First-degree exponent on the long reading product decreases by k.
        if not sum(
            (-1) ** l * c(k, l) * c(a + v - k + l - 1, a - 1) * c(b + u - l - 1, b - 1)
            for l in range(min(k, u) + 1)
        ):
            return False
    return True


def beta():
    ok = n = terms = 0
    state = sha256()
    for a in range(1, 10):
        for b in range(1, 11 - a):
            for u in range(15):
                for v in range(15):
                    values = direct(a, b, u, v)
                    answer = all(values)
                    assert answer == fast(a, b, u, v)
                    if a + b <= 3:
                        assert answer == (
                            min(u, v) == 0 or a == 2 and u == 1 or b == 2 and v == 1
                        )
                    if u >= a and v >= b:
                        assert values[u + v - (a + b - 1)] == 0
                    elif u < a:
                        for k in range(u + v + 1):
                            j = u + v - k
                            integer = sum(
                                (-1) ** l
                                * c(k, l)
                                * c(a + v - k + l - 1, a - 1)
                                * c(b + u - l - 1, b - 1)
                                for l in range(min(k, u) + 1)
                            )
                            assert (
                                values[j] * f(k)
                                == (-1) ** u
                                * f(a - 1)
                                * f(b - 1)
                                * f(u)
                                * f(v)
                                * integer
                            )
                    ok += answer
                    n += 1
                    terms += len(values)
                    state.update((str((a, b, u, v, values)) + "\n").encode())
    return dict(tests=n, nonzero=ok, coefficients=terms, sha256=state.hexdigest())


def exterior():
    # Work with the exterior monomial basis. Covector powers are monomials
    # in sorted variable indices. An insertion in slot j contributes (-1)^j.
    def wedge(A):
        I, L = A
        for i in range(H):
            if i not in I:
                yield (-1) ** sum(s < i for s in I), (
                    tuple(sorted(I + (i,))),
                    tuple(sorted(L + (i,))),
                )

    def delta(A):
        I, L = A
        for j, i in enumerate(I):
            n = L.count(i)
            if n:
                l = list(L)
                l.remove(i)
                yield n * (-1) ** j, (I[:j] + I[j + 1 :], tuple(l))

    from itertools import combinations_with_replacement

    totals = []
    for H in range(2, 8):
        tests = 0
        for p in range(H):
            for I in combinations(range(H), p):
                for r in range(5):
                    for L in combinations_with_replacement(range(H), r):
                        target = {(I, L): p - r - H}
                        for a, b in ((delta, wedge), (wedge, delta)):
                            for m, B in a((I, L)):
                                for n, C in b(B):
                                    target[C] = target.get(C, 0) + m * n
                        assert not any(target.values())
                        tests += 1
        totals.append(tests)
    return totals


if __name__ == "__main__":
    print(json.dumps(dict(beta=beta(), exterior=exterior()), indent=2))
