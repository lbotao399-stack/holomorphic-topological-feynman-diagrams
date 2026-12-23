"""Integrated transport on one marked two-form modulo total alternation."""

import sys
from collections import Counter
from itertools import combinations
from math import comb
from pathlib import Path

root = Path(__file__).resolve().parents[3]
sys.path.insert(
    0, str(root.parent / "curvature-coupling/third-order/uniqueness/weight25")
)
from rows import add, dual, factor, mul, powers


def exterior(n, unit, jets, maximum, weight):
    """Newton identities with the excess over the intrinsic jet degree."""
    terms = []
    for j, character in jets.items():
        for k in range(1, maximum + 1):
            if k * j > weight:
                break
            psi = [0] * n
            for i, x in enumerate(character):
                psi[k * i % n] += x if k % 2 else -x
            terms.append((k * j, k, psi))
    result = {(0, 0): unit}
    for i in range(1, maximum + 1):
        for j in range(weight + 1):
            row = [0] * n
            for cost, count, psi in terms:
                prev = result.get((i - count, j - cost))
                if prev is not None:
                    row = add(row, mul(psi, prev))
            if any(row):
                assert all(x >= 0 and x % i == 0 for x in row)
                result[i, j] = [x // i for x in row]
    return result


def dimensions(n=19):
    if not __debug__:
        raise RuntimeError("Enable assertions")
    # The largest excess is fifteen minus the weight of two two-forms.
    maximum = 11
    assert n > 4 + 6 + 3 and all(n % i for i in range(2, n))
    seen = set()
    counts = Counter()
    for z in combinations(range(n), 5):
        if sum(z) % n or z in seen:
            continue
        orbit = {tuple(sorted(i * k % n for i in z)) for k in range(1, n)}
        seen.update(orbit)
        H = powers(n, maximum + 2, z)
        det = factor(n, z)
        koszul = [mul(det, v) for v in powers(n, 5, z, True)]
        vectors = {
            j: add(mul(H[j + 1], dual(H[1])), H[j], -1) for j in range(1, maximum + 1)
        }
        forms = {j: add(mul(H[j + 1], H[1]), H[j + 2], -1) for j in range(maximum + 1)}
        X = exterior(n, H[0], vectors, 6, maximum)
        F = exterior(n, H[0], forms, 5, maximum)
        for r in range(1, 5):
            weight = 15 - 2 * (r + 1)
            for j in range(weight + 1):
                # F tensor exterior^r F minus exterior^(r+1) F.
                row = [0] * n
                for l in range(j + 1):
                    if (r, j - l) in F:
                        row = add(row, mul(forms[l], F[r, j - l]))
                if (r + 1, j) in F:
                    row = add(row, F[r + 1, j], -1)
                assert all(v >= 0 for v in row)
                for k in range(min(5, weight - j) + 1):
                    test = dual(mul(koszul[k], row))
                    for h in range(8 - r):
                        if (h, weight - k - j) in X:
                            counts[r, h, k] += len(orbit) * sum(
                                v * b
                                for v, b in zip(test, X[h, weight - k - j], strict=True)
                            )
    assert len(seen) * n == comb(n, 5)
    dims = {}
    for r in range(1, 5):
        for h in range(8 - r):
            values = []
            for k in range(6):
                dim, rem = divmod(counts[r, h, k], (n - 1) * n**3)
                assert dim >= 0 and not rem
                values.append(dim)
            dims[r, h] = sum((-1) ** k * a for k, a in enumerate(values))
            assert dims[r, h] >= 0
    return dims


if __name__ == "__main__":
    for (r, h), d in dimensions().items():
        print("forms", r, "vectors", h, "dimension", d)
