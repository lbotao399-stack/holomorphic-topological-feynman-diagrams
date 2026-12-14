"""Independent affine coefficients and elementary derivatives after a tripod."""

from pathlib import Path
from hashlib import sha256
from itertools import product
from collections import Counter
import runpy, json
from flint import fmpq as Q, fmpz_mat

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1] / "explore/five-d-cs-costello/order-six"
frame = runpy.run_path(str(HERE / "2026-12-13-cartan-star.py"))["frame"]


def coefficients(C, arms, e, y):
    fixed = [i + 1 if i not in arms else 0 for i in range(15)]
    fixed[e] = y

    def det(x):
        t = fixed.copy()
        for i, r in zip(arms, x):
            t[i] = r
        return int(
            (
                fmpz_mat([[v * s for v, s in zip(row, t)] for row in C])
                * fmpz_mat(C).transpose()
            ).det()
        )

    # Read the three linear and three mixed coefficients of the full metric.
    c = det((0, 0, 0))
    D = [det([int(j == i) for j in range(3)]) - c for i in range(3)]
    assert sum(D) % 2 == 0
    B = [sum(D) // 2 - r for r in D]
    mixed = [det([int(j != i) for j in range(3)]) - c - sum(D) + D[i] for i in range(3)]
    assert len(set(mixed)) == 1
    A = mixed[0]
    assert det((1, 1, 1)) == 3 * A + sum(D) + c
    assert A * c == B[0] * B[1] + B[1] * B[2] + B[2] * B[0]
    return A, c, *B


def rational_test(base, slope):
    a0, c0 = base[:2]
    a1, c1 = slope[:2]
    assert min(a0, a1, c1) > 0 and c0 >= 0
    a = Q(a0, a1)
    c = Q(c0, c1)
    delta = a - c
    assert delta >= 0
    # z=sqrt(y+a)+sqrt(y+c). The normalized square roots are u and v.
    # Test both pullbacks in a rational chart with y positive.
    for z in (Q(2 + a + c), Q(4 + a + c)):
        u, v = (z + delta / z) / 2, (z - delta / z) / 2
        up, vp = (1 - delta / z**2) / 2, (1 + delta / z**2) / 2
        y = u * u - a
        yp = 2 * u * up
        assert y > 0 and y == v * v - c and yp == 2 * v * vp == 2 * u * v / z
        A, C, *B = [t + w * y for t, w in zip(base, slope)]
        assert A == a1 * u * u and C == c1 * v * v
        # Divide d atan(B/sqrt(A*C)) by sqrt(a1*c1).
        for i, b in enumerate(B):
            n = slope[i + 2]
            hac = A * C + b * b
            assert hac == (b + B[(i + 1) % 3]) * (b + B[(i + 2) % 3])
            zprime = (n * yp * u * v - b * (up * v + u * vp)) / hac
            yprime = (2 * n * A * C - b * (a1 * C + c1 * A)) / (
                2 * a1 * c1 * u * v * hac
            )
            assert zprime == yp * yprime
    return delta


def run():
    graphs = json.loads((ROOT / "census/receipt_10.json").read_text())["census"][
        "core_rows"
    ]
    ids = sorted(map(int, json.loads((ROOT / "cartan/core.json").read_text())["ranks"]))
    record = sha256()
    counts = Counter()
    for g in ids:
        edges = graphs[g]["edges"]
        C, _ = frame(edges)
        for v in range(10):
            arms = [i for i, h in enumerate(edges) if v in h]
            for e in range(15):
                if e in arms:
                    continue
                a = coefficients(C, arms, e, 0)
                b = coefficients(C, arms, e, 1)
                slope = [y - x for x, y in zip(a, b)]
                assert list(coefficients(C, arms, e, 3)) == [
                    u + 3 * w for u, w in zip(a, slope)
                ]
                assert min(slope) >= 0
                delta = rational_test(a, slope)
                counts["choices"] += 1
                counts["zero_C_at_origin"] += int(a[1] == 0)
                counts["proportional"] += int(not delta)
                counts["vanishing_arm_slope"] += int(any(x == 0 for x in slope[2:]))
                record.update(
                    (",".join(map(str, [g, v, e, *a, *slope])) + "\n").encode()
                )
    assert counts["choices"] == 1680
    return dict(
        counts=counts,
        determinants=1680 * 3 * 8,
        derivatives=1680 * 2 * 3,
        sha256=record.hexdigest(),
    )


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
