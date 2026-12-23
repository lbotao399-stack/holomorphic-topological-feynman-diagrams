"""Contract the Darboux overlap with the rational relative fifth test."""

import subprocess
import sys
from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import cache
from itertools import combinations, product
from math import comb, factorial, prod
from pathlib import Path

base = Path(__file__).resolve().parent
sys.path.insert(0, str(base))
sys.path.insert(0, str(base.parents[2] / "further-twist" / "coherence"))
import axis
import planar
from zfifth import A, D, Y, decomp, functional, generate, letter, mod, prime, spatial

dt, dl = 1, 2


def metoki():
    # Sort Hamiltonian slots by (q power, p power) for block determinants.
    degrees = (1, 1, 3, 3, 4, 4, 5, 5, 6)
    for ijk in product(
        combinations(range(4), 2),
        combinations(range(5), 2),
        combinations(range(6), 2),
        range(7),
    ):
        powers = (0, 1) + sum(ijk[:-1], ()) + ijk[-1:]
        w = tuple(zip(degrees, powers))
        if sum(powers) != 16:
            continue
        s = planar.metoki(w)
        if s % prime:
            sign = (-1) ** sum(
                v > t for i, v in enumerate(powers) for t in powers[i + 1 :]
            )
            yield tuple(sorted((j, h - j) for h, j in w)), s * sign


# The z-independent rotation lift for the quintic test.
def powers(n, s):
    for w in axis.partitions(n, s):
        c = factorial(n) // prod(factorial(k) for k in Counter(w).values())
        yield tuple(Y + i for i in w), c


@cache
def axis_spatial(r, t, k, i, s):
    if i or r:
        return {}
    data = {}
    if t == A:
        for h in range(max(k, 1), 4):
            for y, c in powers(h - k, s):
                data[(A + h - 1,) + y] = F(c * comb(h, k), h)
    elif t == D:
        for h in range(k, 4):
            for y, c in powers(h - k, s):
                data[(D + h,) + y] = -F(
                    c * prod(2 * j + 3 for j in range(k, h)),
                    2 ** (h - k) * factorial(h - k),
                )
    else:
        assert t == Y
        for h in range(4):
            for y, c in powers(h + 1, s + 1):
                data[(D + h,) + y] = -F(
                    c * (s + 1) * factorial(2 * h + 1),
                    4**h * factorial(h) ** 2 * (h + 1),
                )
    return data


def area(file):
    # The first exponent in the area code labels the second plane variable.
    for line in file.read_text(encoding="ascii").splitlines():
        c, *w = map(int, line.split())
        assert len(w) == 18
        h = w[::2]
        i = w[1::2]
        assert sum(h) == 40 and sum(i) == 20 and all(v <= 18 for v in h)
        pairs = [(j, k - j) for j, k in zip(i, h)]
        sign = (-1) ** sum(u > v for k, u in enumerate(pairs) for v in pairs[k + 1 :])
        yield tuple(sorted(pairs)), c * sign


def quintics():
    coeff = axis.top()
    g = (A, A + 1, A + 2, D, D + 1, D + 2, D + 3)
    return {g + tuple(Y + i for i in w): c for w, c in coeff.items() if c}


def coeffu(k, n):
    # Coefficient of p^n in u^k with (1-lambda)^(n-k) suppressed.
    if n == 0:
        return F(int(k == 0))
    if k == 0:
        return F(0)
    return F(k, n) * comb(2 * n - k - 1, n - k) * F(-1, 2) ** (n - k)


def entries(words, top, spatial):
    ghosts = {g for w in words for g in w[:7]}
    forms = {g for w in words for g in w[7:]}
    items = defaultdict(Counter)
    check = defaultdict(Counter)

    def needed(w):
        return w[0] in ghosts and all(g in forms for g in w[1:])

    def put(w, p, j, c, a, l, test=False):
        if p + j in (0, 2) or p + j > top or not c:
            return
        cost = (1 if w[0] < A else decomp(w[0])[1]) + sum(
            sum(decomp(g)[1:]) for g in w[1:]
        )
        assert cost == j
        table = (check if test else items)[w, p, j]
        for r in range(a + 1):
            table[l + r] += c * comb(a, r) * (-1) ** r

    # The two moving-section Hamiltonians, using a common overall minus sign.
    for n in range(top):
        for k in range(n + 1):
            u = coeffu(k, n)
            if k == 0:
                put((dt,), n, 1, u, 0, 0)
            if k == 1:
                put((dt,), n, 1, u, n - k + 1, 0)
            if k == 2:
                put((dt,), n, 1, u / 2, n - k + 1, 0)
                put((dl,), n, 1, u / 2, n - k, 0)
    for g in sorted(forms):
        _, i, j = decomp(g)
        put((dt, g), 0, i + j + 1, F((-1) ** i * j, i + j + 1), i + 1, j)
        put((dl, g), 0, i + j + 1, F((-1) ** i * j, i + j + 1), i, j - 1)

    # Subtract the two integrals of C(z,0) and of the pullback of Q alpha.
    for i in range(top):
        for j in range(top - i):
            w = (letter(D, i, 0), letter(Y, j, 1))
            v = i + j + 1
            if needed(w):
                put(w, 0, v, F(-((-1) ** v), v), v, 0)
    for j in range(1, top + 1):
        for i in range(j - 1):
            for r in range(j - i + 1):
                for w, c in spatial(r, Y, 0, i, j - i - 1).items():
                    if needed(w):
                        put(w, 0, j, -c * F((-1) ** i, j), i + 1, j - i - 1)

    # A_k and B_k on the moving plane, with both b and t evaluated at 1.
    kmax = max(decomp(g)[2] + (decomp(g)[0] == A) for g in ghosts)
    for typ in [A, D]:
        for k in range(kmax + 1):
            power = 2 * k + (typ == D)
            for j in range(top + 1):
                for i in range(j + 1):
                    for r in range(j - i + 1):
                        for w, c in spatial(r, typ, k, i, j - i).items():
                            if not needed(w):
                                continue
                            c = c * F((-1) ** i, 2**k)
                            assert 2 * r + (typ == D) - (j - i) == int(w[0] >= D) - sum(
                                g % 64 for g in w[1:]
                            )
                            for n in range(top + 1 - j):
                                for h in range(min(power, n) + 1):
                                    u = coeffu(h, n) * comb(power, h)
                                    put(w, n, j, u * c, n - h + i, j - i)

                            # Recompute every q-only term by integrating i_X F
                            # at p=0 from the vector lift, without either integral above.
                            if typ == D and j:
                                if j - i:
                                    put(w, 0, j, c * F(j - i, j), i, j - i - 1, True)
                                if i:
                                    put(w, 0, j, c * F(i, j), i - 1, j - i, True)
                            for y in forms:
                                _, v, h = decomp(y)
                                d = j + v + h
                                if d > top:
                                    continue
                                z = tuple(sorted(w + (y,)))
                                a = c * F(h * (-1) ** v, d)
                                if typ == D:
                                    put(
                                        z,
                                        0,
                                        d,
                                        -a * (1 + 2 * k),
                                        i + v + 1,
                                        j - i + h - 1,
                                        True,
                                    )
                                else:
                                    put(z, 0, d, 2 * k * a, i + v, j - i + h, True)
    for key in list(items):
        v = items[key]
        if not any(v.values()):
            del items[key]
        else:
            assert max(k for k, c in v.items() if c) <= sum(key[1:])
    for key in set(items) | set(check):
        w, p, j = key
        if p == 0 and w[0] >= A:
            assert items.get(key, Counter()) == check.get(key, Counter())
    return items


def interpolate(ys):
    result = [0] * len(ys)
    for i, v in enumerate(ys):
        f = [v]
        for j in range(len(ys)):
            if i == j:
                continue
            d = pow(i - j, -1, prime)
            f = [(a - j * b) * d % prime for a, b in zip([0] + f, f + [0])]
        result = [(v + w) % prime for v, w in zip(f, result)]
    return result


def contract(psi, ell, tmp, top, degree):
    items = entries(ell, top, axis_spatial if top == 18 else spatial)
    for w in ell:
        assert sum(g % 64 for g in w[:7]) == len(w) - 7 + (3 if top == 6 else 4)
        assert sum(g % 64 for g in w[7:]) - sum(g >= D for g in w[:7]) == (
            8 if top == 6 else 14
        )
    print(
        "Planar terms, tests, matrix entries",
        len(psi),
        len(ell),
        len(items),
        flush=True,
    )
    path = tmp / "matrix"
    with path.open("w", encoding="ascii") as o:
        print(len(psi), len(ell), len(items), file=o)
        for w, c in psi:
            print(c % prime, *(j * (top + 2) + p for j, p in w), file=o)
        for w, c in ell.items():
            print(mod(c), len(w) + 2, dt, dl, *w, file=o)
        for (w, p, j), v in items.items():
            print(len(w), *w, j, p, *(mod(v.get(i, 0)) for i in range(top + 1)), file=o)
    with path.open("rb") as src:
        lines = (
            subprocess.check_output([tmp / "overlap"], stdin=src)
            .decode("ascii")
            .splitlines()
        )
    for x in lines[:-1]:
        print(x)
    values = list(map(int, lines[-1].split()))
    assert len(values) == degree + 1
    s = interpolate(values)
    print("Integrand modulo", prime, *s)
    value = sum(x * pow(i + 1, -1, prime) for i, x in enumerate(s)) % prime
    print("Integral modulo", prime, value)
    return value


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions")
    tmp = Path(sys.argv[1]).resolve()
    results = functional(tmp / "zfifth", tmp)
    ell = {w: c for (r, w), c in zip(generate(7, False), results) if c and not r}
    assert len(ell) == 7379
    value = contract(list(metoki()), ell, tmp, 6, 32)
    assert value == 110
    value = contract(list(area(tmp / "words22.txt")), quintics(), tmp / "axis", 18, 40)
    assert value == 220
