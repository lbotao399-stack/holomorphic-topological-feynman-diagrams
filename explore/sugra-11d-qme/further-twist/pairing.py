"""One forced ten-input coefficient of the shifted primitive.

Use the published balanced-wave fixture, test the linearized differential
on all its slots, then reconstruct the five graph contributions from the
saved partition ledgers with their integer bounds.
"""

from fractions import Fraction
from itertools import combinations
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
DATA = HERE.parent / "collaboration" / "current_complex" / "mixed_integration"
sys.path.insert(0, str(DATA))
from six_conserving_nodes import fixture, verify_exact  # noqa: E402


def two(p, q):
    return {
        (i, j): a
        for i, j in combinations(range(5), 2)
        if (a := p[i] * q[j] - p[j] * q[i])
    }


def insert(u, f):
    out = [0] * 5
    for (i, j), value in f.items():
        out[j] += u[i] * value
        out[i] -= u[j] * value
    return out


def check():
    (momenta, _), _, samples = fixture()
    plane = {(0, 1): 1}
    assert len(samples) == 60
    checks = 0
    for scale in (Fraction(1), Fraction(-3, 5), Fraction(7, 2)):
        f = {key: coef * scale for key, coef in plane.items()}
        for a in (0, 1):
            q = momenta.copy()
            q[2] = (a, 0, *q[2][2:])
            q[9] = tuple(-sum(row) for row in zip(*q[:9], strict=True))
            assert q[2][2:] == (1, -1, 1) and q[9] == (-1 - a, -1, 0, 0, 0)
            assert not any(map(sum, zip(*q, strict=True)))
            for weight, polar in samples:
                assert weight and len(q) == len(polar) == 10
                assert two(q[9], polar[9]) == plane
                assert all(len(set(i + j)) < 4 for i in f for j in plane)
                terms = []
                for j, (p, u) in enumerate(zip(q[:9], polar[:9], strict=True)):
                    assert sum(x * y for x, y in zip(p, u, strict=True)) == 0
                    # -L_X f, crossing the eight remaining vectors and
                    # moving the selected slot back to its input position.
                    y = two(p, insert(u, f))
                    if y:
                        terms.append(
                            (
                                j,
                                {
                                    k: (-1) ** (1 + 8 + (8 - j)) * v
                                    for k, v in y.items()
                                },
                            )
                        )
                assert terms == [(2, {(0, 2): -scale, (0, 3): scale, (0, 4): -scale})]
                checks += 1
    print("ordered ten-wave tests", checks, "only slot 2 survives with coefficient -t")
    total = verify_exact(DATA / "six_conserving_shapes")
    # Units g/(t*pi^10) and the same signed cycle normalization as the graph.
    ans = total / 4096
    assert ans == Fraction(63, 256)
    print("primitive on converted list in units g/(t*pi^10)", ans)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Replay requires assertions")
    check()
