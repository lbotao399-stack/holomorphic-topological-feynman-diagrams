"""Enclose the three-loop cut by two smaller positive integrals."""

from collections import defaultdict
from math import pi
import numpy as np
import json, sys
import three_cut as t
from flint import arb, ctx

SCALE = 1 << 36


def support(name, data):
    order, U, V, arms, D, det, sides = data
    assert all(set(int(v) for v in p.to_dict().values()) == {1} for p in [U, V, *arms])
    if name == "inner":
        m = [np.array(list(p.to_dict()), dtype=int) for p in [U, *arms]]
        q = [30, 1, 1, 1]
        poly = D
    else:
        m = [np.array(list(V.to_dict()), dtype=int)]
        q = [45]
        poly = det**3 * sum(sides)
    assert len(poly) == (331 if name == "inner" else 648)
    assert min(map(int, poly.to_dict().values())) > 0
    a = 6 * (np.array(list(poly.to_dict()), dtype=int) + 1)
    if name == "outer":
        a[:, :3] += 1
    return m, a, list(map(int, poly.to_dict().values())), q


def optimize(M, a, q):
    b = a[:, :8].astype(float)
    X = np.zeros_like(b)
    for k in range(50):
        W = []
        H = 0
        dev = b.copy()
        for T, r in zip(M, q):
            L = T[:, :8]
            v = X @ L.T
            v -= v.max(axis=1)[:, None]
            w = np.exp(v)
            w /= w.sum(axis=1)[:, None]
            W.append(w)
            mu = w @ L
            dev -= r * mu
            H += r * (
                np.einsum("bi,ij,ik->bjk", w, L, L, optimize=True)
                - mu[:, :, None] * mu[:, None, :]
            )
        if np.abs(dev).max() < 1e-11:
            return W
        step = np.linalg.solve(H, dev[:, :, None])[:, :, 0]
        X += step / np.maximum(1, abs(step).max(axis=1) / 1.2)[:, None]
    raise Exception(dev.min(), dev.max())


def balance(M, a, q):
    weights = optimize(M, a, q)
    assert all(np.all((0 <= w) & (w <= 1)) for w in weights)
    assert np.max(a) <= 45
    W = [np.rint(SCALE * r * w).astype(np.int64) for w, r in zip(weights, q)]
    for u, r in zip(W, q):
        u[:, 0] += SCALE * r - u.sum(axis=1)
        assert np.all(u.sum(axis=1) == SCALE * r)
    target = SCALE * a
    v = W[0]
    keys = {tuple(row): i for i, row in enumerate(M[0])}
    for j in range(8):
        for row, k in keys.items():
            if row[j] or not row[8]:
                continue
            key = list(row)
            key[j] = 1
            key[8] = 0
            h = keys.get(tuple(key))
            if h is None:
                continue
            residual = target[:, j] - sum(w @ m[:, j] for w, m in zip(W, M))
            v[:, h] += residual
            v[:, k] -= residual
            break
    for m, w, r in zip(M, W, q):
        assert np.all((m == 0) | (m == 1))
        assert np.max(w) <= 45 * SCALE
        assert np.all(w > 0) and np.all(w.sum(axis=1) == SCALE * r)
        assert w.shape[1] == len(m)
    assert np.array_equal(sum(w @ m for w, m in zip(W, M)), target)
    return np.concatenate(W, axis=1)


def classes(M, S):
    # Group equal suffix polynomials after removing the bit set S.
    groups = defaultdict(lambda: defaultdict(list))
    k = 0
    for j, T in enumerate(M):
        for row in T:
            mask = sum(int(a) << i for i, a in enumerate(row))
            groups[j, mask & S][mask & ~S].append(k)
            k += 1
    merged = defaultdict(lambda: defaultdict(list))
    for dic in groups.values():
        key = tuple(sorted(dic))
        for mask, ids in dic.items():
            assert len(ids) == 1
            merged[key][mask].extend(ids)
    return list(merged.values())


def branches(parts, i):
    for cls in parts:
        left = []
        right = []
        for mask, ids in cls.items():
            (right if mask >> i & 1 else left).extend(ids)
        if left and right:
            yield left, right


def choose(M, W):
    # Dynamic programming for trial order and exact beta checks afterward.
    choices = {}
    best = {}
    w = W.astype(float) / (6 * SCALE)
    for S in range(510, -1, -1):
        if S.bit_count() == 8:
            best[S] = np.zeros(len(W))
            continue
        parts = classes(M, S)
        slot = np.full(len(W), -1)
        value = np.full(len(W), np.inf)
        for i in range(9):
            if S >> i & 1:
                continue
            P = list(branches(parts, i))
            if not P:
                continue
            h = 0
            for a, b in P:
                x = w[:, a].sum(axis=1)
                y = w[:, b].sum(axis=1)
                h += x * y / (x + y)
            trial = best[S | 1 << i] + 0.5 * np.log(2 * pi / h) + 1 / (12 * h)
            slot[trial < value] = i
            value = np.minimum(value, trial)
        assert slot.min() >= 0
        best[S] = value
        choices[S] = slot
    return choices


def certify(name, data):
    M, a, c, q = support(name, data)
    W = balance(M, a, q)
    trial = choose(M, W)
    cache = {}
    total = arb(0)
    for k, row in enumerate(W.tolist()):
        S = 0
        log = arb(0)
        for step in range(8):
            i = int(trial[S][k])
            assert 0 <= i < 9 and not S >> i & 1
            if (S, i) not in cache:
                cache[S, i] = list(branches(classes(M, S), i))
            pairs = [
                (sum(row[j] for j in u), sum(row[j] for j in v)) for u, v in cache[S, i]
            ]
            assert pairs
            # Up to a common scale, the reciprocal Hölder powers are xy/(x+y).
            h = sum(arb(x * y) / (x + y) for x, y in pairs)
            for x, y in pairs:
                l = arb(x * y) / (x + y) / h
                A = x / (6 * SCALE * l)
                B = y / (6 * SCALE * l)
                log += l * (A.lgamma() + B.lgamma() - (A + B).lgamma())
            S |= 1 << i
        total += c[k] * log.exp()
    return total


if __name__ == "__main__":
    ctx.prec = 128
    d = t.forms(sys.argv[1])
    inner = certify("inner", d)
    outer = certify("outer", d)
    assert inner < arb(34576) / 10**6
    assert outer < arb(11884) / 10**8
    assert inner * outer / (8 * arb.pi() ** 3) < arb(1657) / 10**11
    print(
        json.dumps(
            dict(
                inner_upper6=34576,
                outer_upper8=11884,
                T1055_upper11=1657,
                terms=[331, 648],
            ),
            indent=2,
        )
    )
