"""Independent primal curl space and gauge rank tests, before the quotient-ring operations."""

from math import comb
from collections import Counter
import json
from flint import fmpz_mat, fmpz_mpoly_ctx


# Combinations of one merged scalar with the partner and three free scalars.
def sorted_slot(ex):
    return tuple(sorted(ex[:2]) + sorted(ex[2:4]) + [ex[4]])


def curls(m):
    for k in range(m + 1):
        for a in range(m - k + 1):
            for b in range((m - k - a) // 2 + 1):
                c = m - k - a - b
                X = Counter()
                Y = Counter()
                for j in range(k + 1):
                    X[sorted_slot([j, a, b, c, k - j])] += comb(k, j)
                    Y[sorted_slot([b, c, j, a, k - j])] += comb(k, j)
                yield X
                yield Y


def rank(columns):
    index = sorted(set().union(*(row.keys() for row in columns)))
    if not index:
        return 0
    return fmpz_mat([[row[x] for x in index] for row in columns]).rank()


def gauge(source, u, v, restriction):
    images = []
    weights = (u, u, v, v, -u - v)
    for col in source:
        K = Counter()
        for p, c in col.items():
            if restriction and p[4]:
                K[0, p] += c
            for i, x in enumerate(p):
                for j in range(1, x + 1):
                    q = list(p)
                    q[i] -= j
                    K[j, sorted_slot(q)] += c * weights[i] * comb(x, j)
        images.append(K)
    return rank(images)


def lifts(m, u, v):
    # Check the actual four series and both resonances, with normalized orbit sums.
    ring = fmpz_mpoly_ctx.get(("x1", "x2", "y1", "y2", "z"))
    x, X, y, Y, z = ring.gens()
    s = x + y + z
    w = v * X - u * Y
    a = u * y - v * x
    pol = [s**m, s ** (m - 1) * a, s ** (m - 1) * w, s ** (m - 2) * a * w]
    if 2 * u + v == 0:
        pol.append((x + X + y) ** m)
    if u + 2 * v == 0:
        pol.append((y + Y + x) ** m)
    rows = []
    for f in pol:
        row = Counter()
        for p, c in f.terms():
            row[sorted_slot(p)] += int(c)
        rows.append(row)
    return rows


def run():
    cases = []
    for m in range(10):
        S = list(curls(m))
        all_rank = rank(S)
        for u, v in [(1, 2), (1, -2), (2, -1), (2, 3)]:
            resonance = int(not (2 * u + v) * (u + 2 * v))
            g = gauge(S, u, v, False)
            R = gauge(S, u, v, True)
            assert all_rank - g == ([1, 2, 4, 5, 5][m] if m < 5 else 4 + resonance)
            assert all_rank - R == ([1, 1, 2, 1, 1][m] if m < 5 else resonance)
            if m >= 5:
                cols = lifts(m, u, v)
                assert gauge(cols, u, v, False) == 0
                assert rank(cols) == all_rank - g and rank(S + cols) == all_rank
            cases.append([u, v, m, len(S), all_rank, g, R])
    print(
        json.dumps(
            {
                "columns": [
                    "u",
                    "v",
                    "m",
                    "mergers",
                    "curl_rank",
                    "gauge_rank",
                    "with_partner_derivative",
                ],
                "cases": cases,
            },
            indent=2,
        )
    )


if __name__ == "__main__":
    run()
