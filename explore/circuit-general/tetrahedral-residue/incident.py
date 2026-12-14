"""Exact polynomial classification for a bounded incident pair, with no q cutoff."""

from collections import defaultdict
from functools import cache
import sys
from itertools import combinations, permutations, product
from math import comb, factorial as fac, prod
import json
from pathlib import Path
from flint import fmpz, fmpz_poly, fmpz_mpoly_ctx
from prime import determinant, odd

N, A = fmpz_mpoly_ctx.get(("n", "a")).gens()
EDGES = list(combinations(range(5), 2))


@cache
def choices(r):
    y, x, R, s, t = fmpz_mpoly_ctx.get(tuple("yxRst")).gens()
    block = (
        y * (R - (1 + R) * s - (1 + x * R) * t + s * s - (1 + x) * s * t + x * t * t)
        + y * y * s * t
    )
    out = []
    for H in range((r + 1) // 2, r + 1):
        for (u, e, w, J, K), g in (block**H).terms():
            if u == r:
                out.append((H, int(g), int(J), int(K), int(e), int(w)))
    return out


def polynomial(d, j, l, r):
    k = d - j
    b = N + l - r - A
    values = {}

    def falling(z, length):
        assert length >= 0
        key = (str(z), length)
        if key not in values:
            values[key] = prod((z - i for i in range(length)), start=N * 0 + 1)
        return values[key]

    total = N * 0
    for H, g, J, K, e, w in choices(r):
        i, h = j - J, k - K
        if min(i, h) < 0:
            continue
        c = g * (fac(r) // fac(H)) * (fac(j) // fac(i)) * (fac(k) // fac(h))
        term = c * falling(N - H - h, i) * falling(N - H - i, r + j - H - i)
        for v in range(i + h + 1):
            total += (
                term
                * ((-1) ** (d + w + i + v) * comb(i + h, v))
                * falling(A, e + v)
                * falling(b, d + w - e - v - r)
                * falling(b + k - l, d - r + H - J - e - v)
                * falling(A + j - l, H - K - w + e + v)
            )
    return total


def labels(n, d, j, l, r, a):
    b = n + l - r - a
    k = d - j
    return (n - l, r, a, b, n + l - d, j, k, b + k - l, a + j - l, n - d + r)


def evaluate_half(f):
    # Multiply by a single power of two to clear all denominators.
    degree = int(f.degrees()[0])
    result = defaultdict(int)
    for (i, j), v in f.terms():
        result[j] += int(v) * (-1) ** i * 2 ** (degree - i)
    assert all(not y for j, y in result.items() if j)
    assert result[0]
    return int(result[0]), degree


def remove_n_factors(f, d):
    # gcd of the coefficients of a^j, including integer content.
    degree, top = map(int, f.degrees())
    coeffs = [[0] * (degree + 1) for _ in range(top + 1)]
    for (i, j), v in f.terms():
        coeffs[j][i] = int(v)
    divisor = fmpz_poly([])
    for row in coeffs:
        divisor = divisor.gcd(fmpz_poly(row))
    assert all(int(x) < max(1, d) for x, mult in divisor.roots())
    g = sum(int(x) * N**i for i, x in enumerate(divisor.coeffs()))
    ans = f // g
    assert ans * g == f
    return ans


def screen(f, candidates):
    degree, top = map(int, f.degrees())
    coeffs = [[0] * (degree + 1) for _ in range(top + 1)]
    for (i, j), v in f.terms():
        coeffs[j][i] = int(v)
    coeffs = list(map(fmpz_poly, coeffs))

    def specialize(n):
        return fmpz_poly([c(n) for c in coeffs])

    for p in (23, 29, 31, 37, 41, 43, 47, 53, 59, 61):
        if len(candidates) < 2 * p:
            break
        good = set()
        for t in range(p):
            g = specialize(t)
            if any(g(a) % p == 0 for a in range(p)):
                good.add(t)
        candidates = [n for n in candidates if n % p in good]
    for n in candidates:
        g = specialize(n)
        assert g
        for a, _ in g.roots():
            yield n, int(a)


def divisors(k):
    ds = [1]
    for p, e in fmpz(abs(k)).factor():
        if p != 2:
            ds = [a * int(p) ** j for a in ds for j in range(e + 1)]
    return sorted(ds)


def canonical(m):
    # All five permutations of the omitted vertex and all its inversions,
    # then optional complementation.
    n = sum(m) // 5

    def complement(z):
        return tuple(n - i for i in z)

    variants = [m]
    for v in range(5):
        variants.append(
            tuple(
                (
                    k
                    if v in e
                    else n - m[EDGES.index(tuple(sorted(set(range(5)) - {v} - set(e))))]
                )
                for e, k in zip(EDGES, m)
            )
        )
    best = tuple(m)
    for order in permutations(range(5)):
        ix = [EDGES.index(tuple(sorted((order[i], order[j])))) for i, j in EDGES]
        for z in variants:
            w = tuple(z[i] for i in ix)
            best = max(best, w, complement(w))
    return best


def direct(polys):
    # Check actual determinant coefficients, including all boundary cases.
    f = determinant()
    checks = []
    for n in range(1, 9):
        table = (f**n).to_dict()
        comparisons = 0
        for (d, j, l, r), T in polys.items():
            if d > n:
                continue
            for a in range(n + 1):
                m = labels(n, d, j, l, r, a)
                if min(m) < 0 or max(m) > n:
                    continue
                v = int(table.get(m[1:4] + m[4:7], 0))
                assert int(T(n, a)) * fac(n) * fac(n - r - j) == (-1) ** (
                    n + l
                ) * v * prod(fac(m[i]) for i in [1, 2, 3, 5, 6, 7, 8])
                comparisons += 1
        checks.append(comparisons)
    return checks


def main(limit):
    table = []
    polys = {}
    for d in range(limit + 1):
        tested = cases = largest = 0
        good = defaultdict(list)
        for j, l, r in product(range(d // 2 + 1), repeat=3):
            T = polynomial(d, j, l, r)
            if d <= 8:
                polys[d, j, l, r] = T
            x, h = evaluate_half(T)
            assert (
                x * 2 ** (2 * d + j)
                == (-1) ** (j + l)
                * odd(l)
                * odd(d - l)
                * odd(d - r)
                * odd(r + j)
                * 2**h
            )
            f = remove_n_factors(T, d)
            value, _ = evaluate_half(f)
            ns = [t // 2 for t in divisors(value) if t // 2 >= max(1, d)]
            tested += len(ns)
            if ns:
                largest = max(largest, ns[-1])
            for n, a in screen(f, ns):
                m = labels(n, d, j, l, r, a)
                if min(m) >= 0 and max(m) <= n:
                    assert T(n, a) == 0
                    good[canonical(m)].append([j, l, r, a])
                    cases += 1
        record = dict(
            d=d,
            polynomials=(d // 2 + 1) ** 3,
            tests=tested,
            max_n=largest,
            cases=cases,
            classes=[
                dict(q=2 + sum(m) // 5, labels=m, parameters=good[m])
                for m in sorted(good, key=lambda m: (sum(m), m))
            ],
        )
        table.append(record)
        print(
            d,
            tested,
            largest,
            cases,
            [(z["q"], len(z["parameters"])) for z in record["classes"]],
            file=sys.stderr,
            flush=True,
        )
    original = json.loads(Path(__file__).with_name("tetrahedron.json").read_text())
    known = set()
    for row in original["orbits"]:
        for t in row["zeros"]:
            m = t["labels"]
            if any(
                sum(sorted(x for e, x in zip(EDGES, m) if v in e)[:2]) <= limit
                for v in range(5)
            ):
                known.add(canonical(m))
    assert known == {
        x["labels"] for row in table for x in row["classes"] if x["q"] <= 40
    }
    print(json.dumps(dict(direct=direct(polys), table=table), indent=1))


if __name__ == "__main__":
    main(10)
