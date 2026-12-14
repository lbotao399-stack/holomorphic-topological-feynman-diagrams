"""Independent six-loop ladder calculation by a finite Gaussian expansion and real Euler calibration."""

from collections import Counter
from contextlib import redirect_stdout
from itertools import combinations
import json
from math import comb, factorial, lcm, prod
from pathlib import Path
import sys

from flint import fmpq as Q

root = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(root / "explore/circuit-general/bulk3-angular/path-end"))
import endpoint
import euler


def gamma(n):
    return factorial(n - 1)


def beta(n, m):
    return Q(gamma(n) * gamma(m), gamma(n + m))


def inverted(u, v, d=5, q=8):
    """Integrate the last point after inversion, including both unit powers of its neighbour."""
    result = Counter()
    L = u + v + d - 2 * q
    for j in range(L + 1):
        n = L - j
        gauss = Q(
            comb(L, j) * gamma(q + L) * gamma(v + d - q - j),
            gamma(q + n) * gamma(v) * gamma(d),
        )
        for i in range(n + 1):
            for k in range(n - i + 1):
                h = n - i - k
                a = 1 + q - v + j + h + k
                b = 1 + v + d - q - j - k
                result[a, b] += (
                    (-1) ** k
                    * comb(n, i)
                    * comb(n - i, k)
                    * gauss
                    * beta(q - d + j + i + k, q - v + j + h + k)
                )
    return result


def faces(A, B, c):
    """Return the distribution of the strict margins on all proper nontrivial vertex subsets."""
    assert len(A) == len(B)
    d = len(A)
    edges = {(0, i + 2): x for i, x in enumerate(A)}
    edges.update({(1, i + 2): x for i, x in enumerate(B)})
    edges.update({(i + 2, i + 3): 5 for i in range(d - 1)})
    edges[0, 1] = c
    assert min(edges.values()) > 0 and sum(edges.values()) == 8 * (d + 1)
    margins = Counter()
    for n in range(2, d + 2):
        for I in combinations(range(d + 2), n):
            margin = 8 * (n - 1) - sum(
                w for (u, v), w in edges.items() if u in I and v in I
            )
            assert margin > 0
            margins[margin] += 1
    return {str(m): t for m, t in margins.items()}


def main():
    terms = Counter()
    checks = []
    for u, v, sign in [(6, 7, 1), (7, 6, 1), (7, 7, -1)]:
        checks.append(faces([6, 1, 1, 1, u], [1, 1, 1, 1, v], 2 if sign > 0 else 1))
        for k, c in inverted(u, v).items():
            terms[k] += sign * c
    constant = -Q(gamma(5) ** 5 * gamma(6) ** 2, 16)
    rows = {}
    for (u, v), coef in sorted(terms.items()):
        if not coef:
            continue
        p = [5, u, v, 1, 1, 5, 14 - u - v, 1, 6, 1, 1, 5]
        checks.append(faces([6, 1, 1, u], [1, 1, 1, v], 14 - u - v))
        assert sum(p) == 40 and 1 <= min(p) <= max(p) <= 7
        rows[tuple(8 - x for x in p)] = coef * constant / prod(gamma(x) for x in p)
    den = lcm(*(int(v.denominator) for v in rows.values()))
    scalar = dict(
        core_edges=endpoint.EDGES,
        q=8,
        terms=[(k, int(v * den)) for k, v in rows.items()],
        denominator=den,
    )
    assert len(rows) == 7 and den == 691200
    proof = {}
    plane = endpoint.from_record(scalar, proof, reverse=True)
    with redirect_stdout(sys.stderr):
        bank, originals, _ = euler.calibrate()
    terminal = euler.evaluate(plane, bank, originals)
    return dict(face_margins=checks, scalar=scalar, proof=proof, terminal=terminal)


if __name__ == "__main__":
    print(json.dumps(main(), sort_keys=True, indent=1))
