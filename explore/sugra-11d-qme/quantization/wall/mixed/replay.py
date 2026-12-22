"""Companion weights and vertical resonance on normal Laurent symbols."""

from collections import Counter
from itertools import combinations
from math import prod


def ranks(r, exterior):
    # Columns are normal derivatives alpha=(r,r,r)+1_S, with exterior dz_S.
    # z_i d^alpha delta = -alpha_i d^(alpha-e_i) delta.
    slots = list(combinations(range(3), exterior))
    matrix = []
    for s in slots:
        alpha = tuple(r + (i in s) for i in range(3))
        out = Counter()
        beta = (alpha[0] + 1, alpha[1] - 2, alpha[2])
        out[s, beta] += alpha[1] * (alpha[1] - 1)
        if 0 in s and 1 not in s:
            beta = (alpha[0], alpha[1] - 1, alpha[2])
            out[(1,) + s[1:], beta] -= 2 * alpha[1]
        matrix.append(
            [
                out[t, (r + (0 in t) + 1, r + (1 in t) - 2, r + (2 in t))]
                for t in slots
            ]
        )
    assert all(not matrix[i][j] for i in range(3) for j in range(i))
    det = prod(matrix[i][i] for i in range(3))
    assert det > 0
    return det


def weights():
    raw = (0, -1, 5, 1, 3)
    rows = [(1, (0, 3)), (2, (3, 4)), (2, (2, 3))]
    found = []
    for exterior, pair in rows:
        allowed = set()
        for r in range(8):
            k = 3 * r + exterior
            for total in range(8 - r):
                # Number of horizontal q derivatives.
                horizontal = 2 * (7 - 6) + 2 - exterior + 2 * (6 - r - total)
                q = horizontal // 2
                assert q == 7 - r - total
                for b_slots in range(8):
                    target = (
                        7 * sum(raw)
                        - 5 * 6
                        - sum(raw[2:])
                        - k * raw[3]
                        + sum(raw[i] for i in pair)
                    )
                    excess = 3 * total - 4 * b_slots - q - target
                    monomials = [
                        (i, j)
                        for i in range(excess // 4 + 1)
                        for j in range(excess // 6 + 1)
                        if 4 * i + 6 * j == excess
                    ]
                    assert len(monomials) <= 1
                    for i, j in monomials:
                        assert 7**i * 6**j
                        assert r >= 2 or total - b_slots >= 5
                        allowed.add((i, j))
        found.append(allowed)
        print("exterior pair", pair, "possible powers of b and c", sorted(allowed))
    assert found == [{(0, 0), (1, 0)}, set(), {(0, 0)}]


if __name__ == "__main__":
    weights()
    for r in range(2, 8):
        print("r", r, "output determinants", ranks(r, 1), ranks(r, 2))
