"""Two-block restriction on invariant sections with at most one normal power."""

from pathlib import Path
from random import Random
from runpy import run_path

import numpy as np
from flint import nmod_mat

dim = run_path(
    str(Path(__file__).resolve().parents[1] / "plane-thirteen-74" / "moments.py")
)["dim"]
p = 251


def powers(e, k=2):
    if not e:
        yield ()
    for i in range(k, min(e, 6) + 1):
        for v in powers(e - i, i):
            yield (i,) + v


def sample(rng, a):
    blocks = [list(range(a)), list(range(a, 6))]
    while True:
        u = [rng.randrange(1, p) for i in range(6)]
        for t in blocks:
            u[t[0]] = -sum(u[i] for i in t[1:]) % p
        if all(u[t[0]] or len(t) == 1 for t in blocks):
            break
    n = 4 if a == 1 else 3
    X = np.zeros((6, n), dtype=np.int64)
    j = 0
    for t in blocks:
        if len(t) == 1:
            X[t[0], j] = 1
            j += 1
            continue
        for k in t[1:]:
            if k == 5:
                continue
            X[k, j] = 1
            X[t[0], j] = -pow(u[t[0]], -1, p) * u[k] % p
            j += 1
    u = np.array(u, dtype=np.int64)
    assert j == n
    X = (X - X.sum(0) * pow(6, -1, p)) % p
    assert all(not np.any(u[t] @ X[t] % p) for t in blocks)
    U = np.array([u**i % p for i in range(7)])
    return U.sum(1) % p, (U @ X % p).T


def main():
    if not __debug__:
        raise RuntimeError("Assertions required")
    rng = Random(0)
    samples = [
        sample(rng, a)
        for a, total in enumerate((355, 205, 170), 1)
        for _ in range(total)
    ]
    sums = np.array([w for w, _ in samples])
    linear = np.concatenate([f for _, f in samples])
    rows = np.repeat(np.arange(len(sums)), [len(f) for _, f in samples])

    def terms(e):
        for v in powers(e):
            val = np.ones(len(sums), dtype=np.int64)
            for j in v:
                val = val * sums[:, j] % p
            yield val

    print("m d e rows columns dimension rank upper bound")
    for d in (0, 1):
        M = (
            np.column_stack(list(terms(40)))
            if d == 0
            else np.column_stack(
                [
                    linear[:, j] * val[rows] % p
                    for j in range(2, 6)
                    for val in terms(40 - j)
                ]
            )
        )
        r = nmod_mat(M.tolist(), p).rank()
        n = dim(6, d, 40)
        print(6, d, 40, *M.shape, n, r, n - r, flush=True)
        assert n - r == (6 if d == 0 else 35)


if __name__ == "__main__":
    main()
