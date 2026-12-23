"""Regular scalar multipliers in ordinary degree eight at T=2."""

from pathlib import Path
from collections import Counter
from functools import cache
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "odd"))
from regular import K, derivative, corrections, reorder, echelon, P, weights


@cache
def words(kind, length, imax, total, lower=(0, 0)):
    if length == 0:
        if total == 0:
            return [((), imax)]
        return []
    out = []
    for i in range(lower[0], imax + 1):
        for j in range(
            max(int(kind == "Y"), lower[1] if i == lower[0] else 0), total + 1
        ):
            x = (kind, i, j)
            if x == K:
                continue
            for rest, remaining in words(
                kind, length - 1, imax - i, total - j, (i, j + int(kind != "Y"))
            ):
                out.append(((x,) + rest, remaining))
    return out


def basis(n, e):
    T = 2
    M = (e + n - 2 * T) // 4
    assert 4 * M == e + n - 2 * T
    out = []
    for b in range(n + 1):
        V = (3 * n - 2 * b + e - 4 * T) // 2
        W = T + n - V
        if V < 0 or W < 0:
            continue
        for L in range(W + 1):
            m = M + L
            for a in range(m + 1):
                for left, i in words("A", n - b, V, a):
                    for mid, j in words("D", b, i, m - a):
                        for right, k in words("Y", L, j, W):
                            if k:
                                continue
                            word = left + mid + right
                            assert tuple(
                                map(sum, zip(*(weights(x) for x in word)))
                            ) == (e, 10 - e, 4)
                            out.append(word)
    assert len(set(out)) == len(out)
    return out


@cache
def expand(x):
    return [((a, b), v) for a, b, v in derivative(x)] + list(corrections(x).items())


def differential(word):
    col = Counter()
    t = 1
    for i, x in enumerate(word):
        for term, q in expand(x):
            w = word[:i] + term + word[i + 1 :]
            sign, odd = reorder(tuple(x for x in w if x[0] != "Y"))
            if sign:
                col[odd + tuple(sorted(x for x in w if x[0] == "Y"))] += q * sign * t
        if x[0] != "Y":
            t = -t
    return {k: v % P for k, v in col.items() if v % P}


def matrix(dom, tgt):
    lookup = {w: i for i, w in enumerate(tgt)}
    return [{lookup[y]: v for y, v in differential(x).items()} for x in dom]


def main():
    if not __debug__:
        raise RuntimeError("Run with assertions")
    print("prime", P)
    for n in [2, 6, 10]:
        source, middle, target = [basis(n + j, 2 - j) for j in [-1, 0, 1]]
        print("n", n, "dimensions", len(source), len(middle), len(target), flush=True)
        incoming = matrix(source, middle)
        outgoing = matrix(middle, target)
        for c in incoming:
            check = Counter()
            for i, v in c.items():
                for j, w in outgoing[i].items():
                    check[j] += v * w
            assert all(z % P == 0 for z in check.values())
        r = len(echelon(incoming))
        s = len(echelon(outgoing))
        assert len(middle) == r + s
        print("ranks", r, s, flush=True)


if __name__ == "__main__":
    main()
