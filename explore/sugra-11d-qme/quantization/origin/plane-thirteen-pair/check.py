"""Both internal and relative positions on the four-plus-two split at weight 74."""

from functools import cache
from pathlib import Path
from runpy import run_path

import numpy as np
from flint import nmod_mat

src = Path(__file__).resolve().parents[1]
dc = run_path(str(src / "plane-thirteen-descent" / "check.py"))
chars = run_path(str(src / "plane-witt-blocks.py"))
ac = dc["ac"]
mon = ac["mon"]
red = ac["red"]
op = dc["op"]
mat = dc["mat"]
exps = dc["exps"]
inv = dc["inv"]
inserted = dc["inserted"]
p = 251


def basis(v):
    """First active cohomology on the four labels, with free rows normalized."""
    data = {}
    for ell in range(4):
        count = chars["one"](4, 3 - ell, v)
        if not count:
            continue
        A = (
            ac["matrix"](4, v - 3, ell)
            if ell
            else np.zeros((0, len(mon(4, v - 3, 0))), dtype=np.int64)
        )
        if len(A):
            H, n = nmod_mat(A.tolist(), p).nullspace()
            U = np.array(H.tolist(), dtype=np.int64)[:, :n]
        else:
            U = np.eye(A.shape[1], dtype=np.int64)
        assert U.shape[1] == count
        J = dc["t"]["piv"](U.T)
        U = U @ dc["t"]["inverse"](U[J]) % p
        assert not np.any(A.astype(np.int64) @ U % p)
        assert np.array_equal(U[J], np.eye(count, dtype=np.int64))
        data[ell] = (U, J)
    return data


@cache
def states(ell):
    D = 12 - ell

    def terms(j):
        return [(a, T) for a in range(D - j + 1) for T in exps(4, D - j - a)]

    return terms(0), [(j, a, T) for j in (1, 2) for a, T in terms(j)]


def act(v, j, a, T):
    """The e_1,e_2 equations. A letter h>0 denotes L_h, a letter h<0 denotes P_{-h}."""

    def shift(h):
        for i, t in enumerate(T):
            if t + h < 0:
                continue
            u, g = inserted(t + h, T[:i] + T[i + 1 :])
            if g:
                yield t, u, g * (-1) ** i

    for t, u, g in shift(j):
        yield (a, u), g * (t + j + 7), 0
    yield (a + j, T), a + 16 - (j + 1) * (2 + 41 - v), 0
    if j == 2:
        for _, u, g in shift(1):
            yield (a + 1, u), 2 * g, 0
    yield (a, T), 1, j
    for t, u, g in shift(-1):
        yield (a, u), -t * g * inv(4), -j - 1
    if a:
        yield (a - 1, T), -a * inv(4), -j - 1


def check(v):
    data = basis(v)
    counts = [0 if ell not in data else data[ell][0].shape[1] for ell in range(4)]

    @cache
    def get(ell, w):
        if w == 0:
            return np.eye(counts[ell], dtype=np.int64)
        h = abs(w)
        A, _ = data[ell + h]
        B, J = data[ell]
        ids = {t: k for k, t in enumerate(mon(4, v - 3, ell))}
        U = np.zeros((len(ids), A.shape[1]), dtype=np.int64)
        for c, t in enumerate(mon(4, v - 3, ell + h)):
            # The inherited action includes five P_h. Four tails and a pair give six.
            for kind in ["L", "P"] if w > 0 else ["P"]:
                for x, k in op(t, kind, h):
                    for y, b in red(x).items():
                        U[ids[y]] += A[c] * (k * b % p)
        U %= p
        H = U[J]
        assert np.array_equal(U, mat(B, H))
        return H

    starts = np.cumsum([0] + [len(states(ell)[0]) * k for ell, k in enumerate(counts)])
    m = int(starts[-1])
    r = sum(len(states(ell)[1]) * k for ell, k in enumerate(counts))
    X = np.zeros((r, m), dtype=np.int64)
    i = 0
    for ell in range(4):
        if ell not in data:
            continue
        for j, a, T in states(ell)[1]:
            for y, k, w in act(v, j, a, T):
                b = ell + abs(w)
                if b not in data:
                    continue
                c = starts[b] + counts[b] * states(b)[0].index(y)
                X[i : i + counts[ell], c : c + counts[b]] += (k % p) * get(ell, w)
            i += counts[ell]
    assert i == r
    rank = nmod_mat((X % p).tolist(), p).rank() if X.size else 0
    old = sum(counts[2:])
    print(
        "v",
        v,
        "orders",
        *counts,
        "columns rows rank upper gain",
        m,
        r,
        rank,
        m - rank,
        old - m + rank,
        flush=True,
    )
    return old, m - rank


def main():
    if not __debug__:
        raise RuntimeError("Assertions required")
    old, new = map(sum, zip(*(check(v) for v in range(1, 40, 2)), strict=True))
    print("four plus two", old, new)
    print("plane upper", 7077 - old + new)
    assert (old, new) == (582, 408)


if __name__ == "__main__":
    main()
