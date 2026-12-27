"""Single-generator bracket matching from a projection on symmetric pairs only."""

from fractions import Fraction as Q
from math import comb, factorial, perm
from pathlib import Path
from runpy import run_path

BASE = Path(__file__).resolve().parent


def exchange_moment(a, b):
    p, q = a
    r, s = b
    return sum(
        (-1) ** j
        * comb(4, j)
        * perm(p, 4 - j)
        * perm(q, j)
        * perm(r, j)
        * perm(s, 4 - j)
        for j in range(5)
    )


def moment():
    operators = run_path(str(BASE / "quantum.py"))
    first = operators["omega"]((13, 0), (0, 13))
    second = operators["unrestricted"]((13, 0), (0, 13))
    assert first == second
    print("chamber and ordered BCH terms", len(first))
    entries = []
    for (n, w), value in first.items():
        if n == 0 and len(w) == 2:
            weight = exchange_moment(*w)
            assert weight == exchange_moment(*reversed(w))
            if weight:
                entries.append((w, value, weight))
    assert len(entries) == 3
    result = 0
    for w, v, x in sorted(entries):
        print("pair", w, v, x, v * x)
        result += v * x
    assert result == Q(251772768, 7)
    print("contraction", result, "on exponentials", result / factorial(13) ** 2)
    return result / factorial(13) ** 2


def single():
    rows = (
        (BASE / "endpoint.log")
        .read_text()
        .split("n, PBW, two probes, three probes,", 1)[1]
    )
    coeffs = []
    for row in map(str.split, rows.splitlines()):
        if not row or not row[0].isdigit():
            continue
        k = int(row[0])
        pbw, two, three, recorded, bulk = map(Q, row[1:])
        value = two - three
        assert k == len(coeffs)
        for i, old in enumerate(coeffs):
            j = k - i
            value -= (
                old * (j + 1) * factorial(4 + 2 * i) / (4**j * factorial(2 * k + 8))
            )
        value *= Q(factorial(2 * k + 8), factorial(2 * k + 4))
        assert value == recorded
        assert (pbw + two - three) * (-1536) * 24**k == bulk
        coeffs.append(value)
    assert len(coeffs) == 7
    print("single marked pair shifts", *coeffs)
    return coeffs[0]


def atan(k, n):
    return sum(Q((-1) ** j, k ** (2 * j + 1) * (2 * j + 1)) for j in range(n))


def main():
    u = single()
    paired = moment()
    v6 = (BASE / "soft_distinct.log").read_text().split("\nu6 ")[1].splitlines()[0]
    a, b = map(Q, v6.split())
    sym = Q(74269156, 5775) / factorial(13) ** 2
    diag = Q(factorial(10), factorial(14))
    c = (a / 1536**2 - sym - u * paired) / diag
    d = (b / 1536**2) / diag
    print("symmetric, earlier shift, diagonal", sym, u * paired, diag)
    print("sigma3^3 P^10 rational and pi^2", c, d)
    assert (
        d < 0 and sym + u * paired + diag * c == a / 1536**2 and diag * d == b / 1536**2
    )
    lower = 16 * atan(5, 24) - 4 * atan(239, 9)
    upper = 16 * atan(5, 25) - 4 * atan(239, 10)
    assert 12827 < 10**15 * (c + d * upper**2) < 10**15 * (c + d * lower**2) < 12828
    print("strict bounds times 10^15", 12827, 12828)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    main()
