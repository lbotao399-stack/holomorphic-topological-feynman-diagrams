"""One quadratic vector and higher four-spinor terms, see vector.md."""

from collections import defaultdict
from functools import cache
from itertools import combinations, combinations_with_replacement, product

TARGET = (10, 9, 9, 9, 7)


@cache
def K():
    out = defaultdict(list)
    for rows in combinations(range(7), 5):
        J = tuple(i for i in range(7) if i not in rows)
        H = sum(rows) - 10
        for z0, z1 in combinations_with_replacement(range(17), 2):
            for z2 in range(z1, 17):
                z = (z2, z2, z1, z1, z0, z0, 0)
                a = tuple(z[i] + r - i + 2 for r, i in enumerate(rows))
                if a[0] > 16 or a[-1] < 0:
                    continue
                D = sum(z[i] for i in rows) - z2 - z1 - z0
                g = tuple(z[i] + 5 + r - i for r, i in enumerate(J))
                out[H, D].append((z, rows, a, g))
    return out


def profiles(beta, q, high, target=TARGET, qc=0, extra=0, shift=0):
    """E includes the current degree qc. Use extra=None for independent Pieri tests."""
    for j in range(q - 13 + beta):
        for k2, k3 in product((0, 1), repeat=2):
            k = k2 + k3
            e = q - 16 + beta + k - j
            for n in range((18 - 2 * beta + j - k) // 2 + 1):
                if high and n > 5:
                    continue
                m = 18 - 2 * beta + j - 2 * n
                A = (m + 1) // 2 + shift
                C = m // 2 - shift
                if A < k2 or C < k3:
                    continue
                for E in range(qc, max(2 * (q - 16) - qc, e) + 1):
                    d = e - E
                    for M in range(E - qc + 1):
                        for W in range(2 * M + 1):
                            for Z in range(
                                max(0, 2 * M - W - E + qc), min(C - k3, 2 * M - W) + 1
                            ):
                                L = 2 * M - W - Z
                                for y in range(min(C - k3 - Z, 5) + 1):
                                    V = C - k3 - Z - y
                                    H = n + y + d + M - W - 8 + beta - j
                                    if not 0 <= H <= 10:
                                        continue
                                    G = A - k2 + H - 5 - d
                                    if G < 0:
                                        continue
                                    for z, rows, a, g in K()[H, d]:
                                        if G < g[1] or G > g[0] + L:
                                            continue
                                        if any(x > y for x, y in zip(a, target)):
                                            continue
                                        delta = 2 * G - sum(g) - L
                                        if (
                                            k2 == 0
                                            and delta > 0
                                            or k2 == 1
                                            and delta < 0
                                        ):
                                            continue
                                        if abs(delta) < g[0] - g[1] - L:
                                            continue
                                        if extra is None:
                                            pass
                                        elif high:
                                            if sum(a[:4]) + M + extra + E + min(
                                                4, n
                                            ) + min(4, y) + V < sum(target[1:]):
                                                continue
                                        elif a[0] + a[1] + M + extra + E + min(
                                            6, n
                                        ) + min(2, y) + V < sum(target[3:]):
                                            continue
                                        yield (
                                            j,
                                            k2,
                                            k3,
                                            n,
                                            E,
                                            M,
                                            W,
                                            Z,
                                            y,
                                            V,
                                            H,
                                            d,
                                            G,
                                            z,
                                            rows,
                                            a,
                                            g,
                                        )


if __name__ == "__main__":
    for b in range(22):
        assert not list(profiles(b, 17, b >= 2))
    print("A, binary spins 0 through 21: empty")
    for b in (0, 1):
        rows = list(profiles(-1 - b, 18, False))
        if b:
            assert not rows
        else:
            assert rows == [
                (
                    0,
                    1,
                    1,
                    1,
                    0,
                    0,
                    0,
                    0,
                    5,
                    3,
                    0,
                    3,
                    0,
                    (3, 3, 0, 0, 0, 0, 0),
                    (0, 1, 2, 3, 4),
                    (5, 5, 2, 2, 2),
                    (0, 0),
                )
            ]
        print("B, spin", b, rows)
