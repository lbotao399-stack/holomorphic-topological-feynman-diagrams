"""Arithmetic controls for path moments in arbitrary even dimension."""

from pathlib import Path
from math import comb, factorial as fac, prod
from itertools import combinations
from collections import defaultdict
from fractions import Fraction as Q
import json
from flint import fmpz_mat

here = Path(__file__).resolve().parent


def moment(q, n):
    # Integral of u^(2n) (1-u²)^(q-2) on [-1,1], by polynomial expansion.
    return sum(Q(2 * (-1) ** i * comb(q - 2, i), 2 * (n + i) + 1) for i in range(q - 1))


def angular():
    norms = {(q, n): moment(q, n) for q in range(3, 22) for n in range(36)}
    checks = 0
    for q in range(3, 21):
        for j in range(1, q - 1):
            power = q - 1 - j
            for n in range(36):
                lhs = comb(power - 1 + 2 * n, 2 * n) * norms[q, n]
                rhs = comb(power + 2 * n, 2 * n) * norms[q, n]
                if n:
                    rhs -= (
                        Q(q - j, 2 * (q - 1))
                        * comb(power - 1 + 2 * n, 2 * n - 2)
                        * norms[q + 1, n - 1]
                    )
                assert lhs == rhs
                checks += 1
    return checks


def shift(m):
    # At the free end m, the internal points are 0,...,m-1.
    E = [(v, h) for v in range(m) for h in (m + 1, m + 2)] + [
        (v, v + 1) for v in range(m)
    ]
    D = [[int(v == i) - int(v == j) for v in range(m)] for i, j in E]
    src = fmpz_mat(D)
    t = [(13 * i + 51) % 17 + 1 for i in range(len(E))]
    G = src.transpose() * fmpz_mat([[x * v for v in r] for x, r in zip(t, D)])
    # Enumerate rooted forests without using a minor test.
    masks = []
    for subset in combinations(range(len(E)), m):
        seen = {m, m + 1, m + 2}
        for _ in range(m):
            for edge in subset:
                i, j = E[edge]
                if i in seen or j in seen:
                    seen.update([i, j])
        if len(seen) == m + 3:
            masks.append(subset)
    assert sum(prod(t[j] for j in sub) for sub in masks) == G.det()
    # One independent check of a two-unit dimension shift.
    if m <= 4:
        out = defaultdict(int)
        for a in masks:
            for b in masks:
                h = tuple(int(j in a) + int(j in b) for j in range(len(E)))
                out[h] += 1
        assert all(max(k) <= 2 and sum(k) == 2 * m for k in out)
        assert (
            sum(v * prod(x**r for x, r in zip(t, k)) for k, v in out.items())
            == G.det() ** 2
        )
    return len(masks)


def cuts(d, u, v, h):
    n = d + 2
    q = d + 3
    edges = [(0, d + 1, h)] + [(i - 1, i, d) for i in range(2, d + 1)]
    for i in range(1, d + 1):
        edges.extend(
            [
                (i, 0, d + 1 if i == 1 else u if i == d else 1),
                (i, d + 1, v if i == d else 1),
            ]
        )
    assert sum(w for _, _, w in edges) == q * (d + 1)
    count = 0
    gap = q
    for state in range(1, (1 << n) - 1):
        if state.bit_count() < 2:
            continue
        value = q * (state.bit_count() - 1) - sum(
            w for a, b, w in edges if state >> a & 1 and state >> b & 1
        )
        inner = (state >> 1) & ((1 << d) - 1)
        m = inner.bit_count()
        c = (inner & ~(inner << 1)).bit_count()
        l, r = inner & 1, inner >> (d - 1)
        k = (state & 1) + (state >> (d + 1))
        if not k:
            assert value == q * (m - 1) - d * (m - c)
        if k == 1:
            assert value >= 2 * m + d * c - d * l - (d + 1) * r > 0
        if k == 2:
            assert value == m + d * c + d + 3 - h - d * l - (2 * d + 3 - h) * r
        gap = min(gap, value)
        count += 1
    assert gap == 1
    return count


def terminal(d, catalog):
    q = d + 3
    scale = Q((-1) ** d * fac(d - 1) ** d * fac(d) ** 2, 2 * q)
    acc = defaultdict(Q)
    total = 0
    for u, v, h in [(d + 1, d + 2, 2), (d + 2, d + 1, 2), (d + 2, d + 2, 1)]:
        sign = 1 if h == 2 else -1
        total += cuts(d, u, v, h)
        if d == 2:
            acc[u, v, 0, 0, 0] += sign * scale
            continue
        S = u + v + d
        degree = S - 2 * q
        assert degree >= 0
        for i in range(degree + 1):
            for j in range(degree - i + 1):
                powers = [i, j, degree - i - j]
                gamma = [S - q - a - k for a, k in zip((u, v, d), powers)]
                assert min(gamma) > 0 and sum(gamma) == S - q
                factor = Q(
                    fac(degree) * prod(fac(g - 1) for g in gamma),
                    prod(fac(k) for k in powers) * prod(fac(a - 1) for a in (u, v, d)),
                )
                acc[1 + gamma[1], 1 + gamma[0], d, 1, 1] += scale * sign * factor
    if d <= 6:
        assert {k: v for k, v in acc.items() if v} == {
            tuple(k): Q(v) for k, v in catalog[d - 1]["endpoint"]
        }
    return dict(
        subsets=total,
        terms=sum(bool(v) for v in acc.values()),
        bound=3 if d == 2 else 2 * d - 3,
    )


def main():
    catalog = json.loads((here / "ladder.json").read_text())
    old = (
        (here.parents[2] / "notes/reviews/2026-12-13-support-period.jsonl")
        .read_text()
        .splitlines()
    )
    for i, line in enumerate(old):
        row = json.loads(line)
        assert row["channels"] == catalog[i]["channels"]
        assert int(catalog[i]["floor_at_10_24"]) * (-1) ** row["d"] > 0
    return dict(
        angular=angular(),
        rooted_forests=[shift(m) for m in range(1, 7)],
        signed_matches=len(old),
        path={d: terminal(d, catalog) for d in range(2, 13)},
    )


if __name__ == "__main__":
    print(json.dumps(main(), indent=2))
