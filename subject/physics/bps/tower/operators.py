"""Ordered CKLLP v4 (3.35) in the jet algebra of n4su2, with x_31 = -x_13."""

import sys
from fractions import Fraction as F
from functools import cache
from itertools import product
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = next(p for p in HERE.parents if (p / ".htp-root").exists())
BRANES = ROOT / "explore/twisted-holography-N4/finiteN_k2"
sys.path[:0] = [
    str(HERE.parent),
    str(ROOT / "code"),
    str(BRANES / "stable-lift"),
    str(BRANES / "threshold"),
]
import boundary
import n4su2 as N
import primary


def convert(poly):
    """Convert the packed traceless entries in primary.py by a signed permutation."""

    def letter(x):
        label, i, j = x
        mask = sum(1 << (k - 1) for k in boundary.KEYS[label][2])
        colour = {(0, 1): 0, (0, 0): 1, (1, 0): 2}[i, j]
        return N.lid(mask, 0, 0, colour)

    out = {}
    for key, v in poly.items():
        seq = [letter(x) for x, i in boundary.ODD_COMPONENTS.items() if (key >> i) & 1]
        for x, i in boundary.EVEN_COMPONENTS.items():
            power = (key >> (len(boundary.ODD_COMPONENTS) + 4 * i)) & 15
            seq.extend([letter(x)] * power)
        s, m = N.ksort(seq)
        assert s and m not in out
        out[m] = v * s
    return out


square, base, middle, top = (
    convert(primary.entries(p)) for p in primary.source_terms()
)
fermions = tuple(N.lid(j, 0, 0, a) for j in (3, 5, 6) for a in range(3))
cartan = N.lid(7, 0, 0, 1)
pairs = (6, -5, 3)


def primary_at(n):
    if n == 0:
        return base
    p = N.plin([(1, N.pmul(square, base)), (n, middle), (F(n * (2 * n + 1), 3), top)])
    for _ in range(n - 1):
        p = N.pmul(square, p)
    return p


def translate(p, i):
    """Odd translation in theta_{i+1}, on derivative and ordinary letters alike."""
    ans = {}
    bit = 1 << i
    for m, v in p.items():
        sign = 1
        for j, x in enumerate(m):
            if not N.LJ[x] & bit:
                y = N.lid(N.LJ[x] | bit, N.LP[x], N.LQ[x], N.LC[x])
                s, key = N.ksort(m[:j] + (y,) + m[j + 1 :])
                if s:
                    N.padd(ans, key, s * sign * v * (-1) ** N.pc(N.LJ[x] >> (i + 1)))
            sign *= (-1) ** N.LPAR[x]
    return ans


def trace(j, k, first=(0, 0), second=(0, 0)):
    """Fundamental trace, in the written order. Negative masks denote a minus sign."""
    d = {}
    for a, b in product(range(3), repeat=2):
        u = N.lid(abs(j), *first, a)
        v = N.lid(abs(k), *second, b)
        s, m = N.ksort((u, v))
        if s:
            N.padd(d, m, (-N.G[a][b] // 2) * s * (-1) ** ((j < 0) + (k < 0)))
    return d


@cache
def graviton(i):
    return N.plin(
        [(1, trace(1 << i, 7)), (-1, trace(pairs[(i + 1) % 3], pairs[(i + 2) % 3]))]
    )


def hair(p):
    return N.plin(
        [
            (1, N.pmul(graviton(i), translate(translate(p, (i + 1) % 3), (i + 2) % 3)))
            for i in range(3)
        ]
    )


def restrict(p):
    """Restrict x_123 to h, retaining every remaining component."""
    out = {}
    for key, v in p.items():
        if all(abs(x - cartan) != 1 for x in key):
            N.padd(out, tuple(x for x in key if x != cartan), v)
    return out


if __name__ == "__main__":
    print("top", top, "square", square)
    for i in range(3):
        w = graviton(i)
        assert not N.Q0(w) and not N.Qn(w, 1)
        print("L_i on w", i, [len(translate(w, j)) for j in range(3)])
    for n in range(5):
        u = primary_at(n)
        v = hair(u)
        assert not N.Q0(u) and not N.Q0(v)
        print(
            n,
            len(u),
            len(v),
            restrict(u).get(fermions, 0),
            restrict(v).get(fermions, 0),
        )
