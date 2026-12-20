"""Simultaneous Ward dimensions from the puncture and the Laurent Euler sum."""

import sys
from collections import Counter
from pathlib import Path

folder = Path(__file__).resolve().parent
weights = folder.parent / "third-order" / "uniqueness" / "weight25"
sys.path.insert(0, str(weights))
from stabilizer import planar, precise, refined


def orbit(m, b):
    """Ordinary fixed-length puncture in degree m + 4 - b."""
    out = Counter()
    for j in range(3):
        for n in range(m + 1):
            for c in range(m - n + 1):
                u = m - n - c
                r = 5 + b + c - 2 * j
                a = u + 3 * c - 15 - 3 * j + 3 * b
                if r < 0 or not 0 <= a <= 6:
                    continue
                assert m + 2 * r + u + c - (2 - j) + 6 - a == m + 4 - b + 25
                assert 3 * (r - 2 + j) + u + 6 - a == 30
                if j:
                    # The two nonzero Koszul degrees exist only in these cases.
                    assert not (n == r == 0 or (n == r == 1 and j == 1))
                    continue
                if n == 0:
                    assert r > 0
                    continue
                normal = precise(u, c, a)
                character = planar(n, r)
                count = sum(
                    v * (character[h] - character[h + 2]) for h, v in normal.items()
                )
                assert count >= 0
                if count:
                    out[n, r, u, c, 6 - a] = count
    if b >= 0:
        assert sum(out.values()) == sum(v for _, v in refined(m, b))
    return out


def check_cech():
    from itertools import combinations

    n = 10
    total = 0
    for twist in [1, -1]:
        signs = {}
        for k in range(n + 1):
            for subset in combinations(range(n), k):
                complement = tuple(i for i in range(n) if i not in subset)
                sig = twist**k * (-1) ** sum(i > j for i in subset for j in complement)
                signs[subset] = sig
                for loc, i in enumerate(subset):
                    omission = (-1) ** loc * signs[subset[:loc] + subset[loc + 1 :]]
                    action = (
                        (-1) ** k * twist * sig * (-1) ** sum(j < i for j in complement)
                    )
                    assert omission + action == 0
                    total += 1
        assert signs[()] == signs[tuple(range(n))] == 1
    print(total, "signed omission identities, both totalizations")
    assert total == 10240


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    check_cech()
    by_length = next(
        line
        for line in (weights / "rows.log").read_text().splitlines()
        if line.startswith("by length ")
    )
    coeffs = list(map(int, by_length.split()[2:]))
    assert len(coeffs) == 26
    for m in range(6, 15):
        # The only degree-zero sheaf entries on and just above the diagonal.
        for b in (-1, -2):
            observed = orbit(m, b)
            n = m - 7 + b
            assert observed == (
                Counter(
                    {(n, 12, 0, 7 - b, 0): 2 * (planar(n, 12)[0] - planar(n, 12)[2])}
                )
                if 3 <= n <= 6
                else Counter()
            )
        diag = sum(orbit(m, -1).values())
        terms = [sum(orbit(m, b).values()) for b in range(8)]
        euler = (-1) ** (m + 5) * coeffs[m]
        product = euler - sum((-1) ** b * v for b, v in enumerate(terms))
        assert product >= 0
        print(
            "m",
            m,
            "Euler",
            euler,
            "below",
            *terms,
            "product",
            product,
            "orbit",
            diag,
            "Ward",
            product + diag,
        )
    # Relative planar cohomology in principal weight 10 vanishes.
    # Recover the balanced chain dimensions and forced ranks.
    dims = [planar(n, 12)[0] - planar(n, 12)[2] for n in range(1, 9)]
    ranks = []
    for n, h in enumerate(dims, 1):
        ranks.append(h - (ranks[-1] if ranks else 0))
        assert 0 <= ranks[-1] <= (dims[n] if n < len(dims) else 0)
    assert dims == [0, 0, 1, 2, 2, 4, 3, 0]
    print("planar length 1..8", *dims, "forced ranks", *ranks)
    assert 2 * (ranks[2] + ranks[3]) == 4


if __name__ == "__main__":
    main()
