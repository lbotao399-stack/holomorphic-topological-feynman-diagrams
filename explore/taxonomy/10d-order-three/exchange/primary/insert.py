"""Root the corrected amplitudes on the eleven-wave Ward test."""

import sys
from fractions import Fraction as F
from functools import cache
from itertools import pairwise, permutations
from math import lcm
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from sewing import (
    PREIMAGES,
    ROOT,
    SHAPES,
    boundary,
    combine,
    parity,
    select,
    theta,
    trace_tags,
    unpack,
    wheel,
)

sys.path.insert(0, str(ROOT / "explore/taxonomy/10d-order-three/small-matrices"))
import replay as rep


@cache
def arrays(shape):
    _, _, X, V, _ = rep.standard(3)
    src = trace_tags(shape)
    # each tuple is a directed ribbon permutation, ignoring cyclic shifts of any trace
    orders = []
    colors = []
    for perm in permutations(range(8)):
        words = [tuple(perm[i] for i in t) for t in src]
        if any(w[0] != min(w) for w in words):
            continue
        if any(len(u) == len(v) and u > v for u, v in pairwise(words)):
            continue
        word = next(w for w in words if 0 in w)
        if 1 not in (word[1], word[-1]):
            continue
        orders.append(perm)
        colors.append(tuple(words))

    @cache
    def value(w):
        a = np.eye(3, dtype=np.int64)
        for i in w:
            b = (
                V[None, :, None, :, :]
                if i == 0
                else (
                    V[None, None, :, :, :]
                    if i == 1
                    else X[np.asarray(rep.SPECS)[:, i - 2], None, None, :, :]
                )
            )
            a = a @ b
        return np.trace(a, axis1=-2, axis2=-1)

    W = np.empty((len(orders), len(rep.SPECS), 4, 4), dtype=np.int64)
    for j, words in enumerate(colors):
        v = 1
        for w in words:
            v = v * value(w)
        W[j] = v
    W = W.reshape(len(orders), -1)
    perms = np.array(orders)
    W *= rep.signs(perms)[:, None]
    assert len(orders) == {(8,): 1440, (2, 2, 4): 270}[shape]
    assert int(abs(W).max()) <= 4
    print(
        "nonvanishing candidate cycles", shape, len(orders), "trace bound", abs(W).max()
    )

    @cache
    def placed(u):
        v = tuple(i for i in range(7) if i not in u)
        x = perms[:, v]
        return (1 << x).sum(axis=1), parity(v + u) * rep.signs(x)

    return W, placed


def response(z, groups):
    """Q1 of a straightened eight-cochain on the fixed two-dimensional block."""
    den = lcm(*(F(v).denominator for v in z.values()))
    total = np.zeros((65536, len(rep.SPECS) * 16), dtype=np.int64)
    bound = 0
    for (shape, (a, b)), c in z.items():
        if 1 in shape:
            continue
        W, pos = arrays(shape)
        ia, sa = pos(a)
        ib, sb = pos(b)
        bound += 4 * len(W) * abs(int(c * den))
        assert bound < 2**58
        np.add.at(total, 256 * ia + ib, (sa * sb * int(c * den))[:, None] * W)
    nonzero = total.any(axis=1)
    assert int(abs(total).max()) * int(nonzero.sum()) < 2**55
    return rep.integrate(
        0,
        den,
        np.nonzero(nonzero)[0],
        total[nonzero].reshape((-1, len(rep.SPECS), 4, 4)),
        rep.path(3),
        expected_groups=groups,
    )


def check():
    t = combine(*[(1, theta(s)) for s in SHAPES])
    single = response(select(t, 1), 691)
    triple = response(select(t, 3), 242)
    v = response(wheel(1), 691)
    u = response(wheel(2), 663)
    p = F(0)
    for key, c in PREIMAGES.items():
        image = boundary(*unpack(key))
        q = c * response(image, 691 if key[0] == "7" else 242)
        if key[0] == "7":
            p += q
        else:
            assert key[0] == "223"
            assert q == triple
    unit = F(82489, 1080)
    assert (single, triple, v, u, p) == tuple(
        unit * i for i in (-11, 8, -224, 32, -203)
    )
    assert single + triple == -F(82489, 360)
    entries = {
        "bare 8": single,
        "bare triple": triple,
        "2+4": v,
        "3+3": u,
        "-Q0 P7": -p,
        "-Q0 P223": -triple,
    }
    for label, x in entries.items():
        print(label, x, "ratio", x / unit)
    assert sum(entries.values()) == 0
    print("corrected Q1 response", sum(entries.values()))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    check()
