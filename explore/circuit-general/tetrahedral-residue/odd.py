"""The cubic-pi coefficient of a tetrahedron from a square root at infinity."""

from fractions import Fraction as Q
from hashlib import sha256
from math import factorial, prod
from pathlib import Path
import gc
import json
import sys

from flint import fmpz_mpoly_ctx

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "five-d-cs-costello/order-six/k4"))
from check_period import powers
from period import period


def odd_gamma(j):
    return Q(factorial(2 * j), 4**j * factorial(j))


def expansion(n):
    """2^j j! times coefficient j in (1-A z-B z^2)^(n-1/2)."""
    v, w, r, s = fmpz_mpoly_ctx.get(tuple("vwrs")).gens()
    A = 2 * (v + r) - (1 + v - w) * (1 + r - s)
    B = (
        4 * v * r
        + (1 + v - w) * (1 + r - s) * (v + r)
        - (v + r) ** 2
        - v * (1 + r - s) ** 2
        - r * (1 + v - w) ** 2
    )
    prev, out = v * 0, v * 0 + 1
    yield out
    for j in range(1, 2 * n):
        prev, out = (
            out,
            (2 * j - 2 * n - 1) * A * out + 4 * (j - 1) * (j - 1 - 2 * n) * B * prev,
        )
        yield out


def level(m):
    n = m - 1
    q = Q(2 * m + 1, 2)
    cases = list(powers(m))
    answer = {}
    for j, pol in enumerate(expansion(n)):
        e = 2 * n - j
        if e > m:
            continue
        for alpha in cases:
            if alpha[5] != e:
                continue
            entry = int(pol[tuple(i - 1 for i in alpha[1:5])])
            f = int(alpha[0] - Q(1, 2))
            scale = (-1) ** n * odd_gamma(f) / odd_gamma(m)
            scale *= Q(
                prod(factorial(v - 1) for v in alpha[1:]),
                factorial(2 * n) * 2**j * factorial(j),
            )
            answer[alpha] = scale * entry
    digest = sha256()
    assert len(answer) == len(cases)
    forced = 0
    extra = []
    for a in cases:
        reference = period(a, q)[1]
        assert answer[a] == reference, (a, answer[a], reference)
        f, i, j, k, l, e = a
        if f + min(i + j, k + l) <= q:
            assert not reference
            forced += 1
        elif not reference:
            extra.append([str(f), i, j, k, l, e])
        digest.update(f"{a} {reference}\n".encode("ascii"))
    counts = [sum((c > 0) - (c < 0) == i for c in answer.values()) for i in (-1, 0, 1)]
    return dict(
        q=str(q),
        orbits=len(cases),
        signs=counts,
        forced=forced,
        exceptional=extra,
        sha256=digest.hexdigest(),
    )


if __name__ == "__main__":
    rows = []
    for m in range(2, 13):
        rows.append(level(m))
        print(rows[-1], file=sys.stderr, flush=True)
        gc.collect()
    print(json.dumps(rows, indent=1))
