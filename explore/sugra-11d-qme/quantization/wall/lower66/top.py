import sys
from itertools import product
from math import prod
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[4] / "type-i" / "exceptional"))
from fifth import P, monomials, roots


def projection():
    r = roots()
    q = r @ r.T // 4
    norm = q**2 + np.maximum(-q, 0) @ np.maximum(q, 0)
    basis = list(monomials(6, 6))
    assert len(basis) == 78

    def value(x, y):
        a, b = r @ x % P, r @ y % P
        w = (np.outer(a, b) - np.outer(b, a)) % P
        return int((norm * ((w**3 % P) ** 2)).sum()) * pow(2**14, -1, P) % P

    u = 51
    table = []
    for _ in range(83):
        sample = []
        for _ in range(16):
            u = (1664525 * u + 1013904223) % (1 << 32)
            sample.append((u >> 8) % P)
        x, y = np.array(sample, dtype=np.int64).reshape(2, 8)
        s = np.array([-1] + [1] * 7)
        f = (value(x, y) + value(s * x, s * y)) * pow(2, -1, P) % P
        h = {
            (a, b): sum(pow(int(i), a, P) * pow(int(j), b, P) for i, j in zip(x, y)) % P
            for a, b in product(range(7), range(7))
            if not (a + b) % 2
        }
        table.append([prod(h[k] for k in t) % P for t in basis] + [f])
    T = np.array(table, dtype=np.int64)
    for i in range(len(basis)):
        j = i + int(np.flatnonzero(T[i:, i])[0])
        T[[i, j]] = T[[j, i]]
        v = T[i] * pow(int(T[i, i]), -1, P) % P
        T = (T - T[:, i, None] * v) % P
        T[i] = v
    assert not np.any(T[len(basis) :])
    c = dict(zip(basis, map(int, T[: len(basis), -1])))
    for r, y in c.items():
        b = sorted(r, key=lambda a: (sum(a), a), reverse=True)
        sig = "".join(str(sum(a)) for a in b)
        if y and sig in ("4422", "6222", "42222", "642", "444", "66", "222222"):
            print(
                "66",
                sig,
                *("".join(map(str, a)) + "0" for a in b),
                y * pow(2 ** len(b), -1, P) % P,
            )


if __name__ == "__main__":
    assert __debug__
    projection()
