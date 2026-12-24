"""Positive ideal in degree four. All indices, followed by the exceptional tests."""

import os
import subprocess
from collections import Counter
from fractions import Fraction as F
from functools import cache
from itertools import product
from pathlib import Path
from runpy import run_path
from tempfile import TemporaryDirectory

here = Path(__file__).resolve().parent
alg = run_path(str(here / "origin" / "plane-eight.py"))
gon, basis, pivot, Transfer, certificate = (
    alg[k] for k in ("gon", "basis", "pivot", "Transfer", "certificate")
)


def comp(n, d):
    if not d:
        if n == 0:
            yield ()
    else:
        for k in range(n + 1):
            for r in comp(n - k, d - 1):
                yield (k,) + r


def systems(n, b, d):
    for k in range(b, n + 1):
        for s in range(n - k + 1):
            u = d - n + 2 * b + s
            if u < 0:
                continue
            for alpha in comp(u, k):
                for parent in product(
                    *(range(i + 1) if a else (i + 1,) for i, a in enumerate(alpha))
                ):
                    h = sum(j == i for i, j in enumerate(parent, 1))
                    q = n - k - h - s
                    if q < 0:
                        continue
                    # 0 is grounded point. 1,...,h are other roots.
                    root = [0]
                    for i, j in enumerate(parent, 1):
                        root.append(max(root) + 1 if j == i else root[j])
                    assert max(root) == h
                    A = [1] * (h + s + 1)
                    B = [0] * (h + 1) + [1] * s
                    edges = Counter()
                    offset = b - k * (k + 1) // 2 - k * s - h - s

                    def edge(i, j, A=A, B=B, edges=edges):
                        if i == j:
                            A[i] += 1
                        else:
                            B[i] += 1
                            B[j] += 1
                            if i * j:
                                edges[min(i, j) - 1, max(i, j) - 1] += 1

                    for i, g in enumerate(root[1:], 1):
                        A[g] -= alpha[i - 1] + 2 * int(i > b)
                        B[g] += 3 if i > b else F(3, 2)
                        j = parent[i - 1]
                        if i != j:
                            offset += j
                            if j > 0:
                                B[g] -= 1
                        for p in range(1, i):
                            if i == j or p >= j:
                                edge(g, root[p])
                        for p in range(h + 1, h + s + 1):
                            edge(g, p)
                    tag = (q, tuple(A[1:]), tuple(B[1:]), tuple(sorted(edges.items())))
                    yield tag, offset, (k, s, alpha, parent)


class PositionTransfer(Transfer):
    """Scale the Witt action of weight j by 2**j to clear denominators."""

    def act(self, v, j):
        v = (0, *v)
        out = []
        for i, t in enumerate(v):
            z = list(v)
            z[i] += j
            doubled = 2 * t + 2 * self.a[i] * (j + 1) + int(2 * self.b[i])
            out.append((tuple(z[1:]), (1 << (j - 1)) * doubled, (1 << j) * int(i == 0)))
        for (i, h), factor in self.c:
            for cut in range(1, j):
                z = list(v)
                z[i] += cut
                z[h] += j - cut
                out.append((tuple(z[1:]), (1 << j) * factor, 0))
        return out


def ranks(x, q, limit, d):
    out = len(pivot(x, q, limit, d)[0]) if q else 0
    inc = len(pivot(x, q + 1, limit, d)[0])
    return out, inc


@cache
def possible(tag):
    q, a, b, c = tag
    if not a:
        return set(gon(q))
    if len(a) == 4:
        # Pure alternating tails at degree zero, by the Vandermonde calculation.
        assert q == 0 and not c and a == b == (1, 1, 1, 1)
        return {6}
    x = PositionTransfer(a, b, c)
    if len(a) == 1:
        lower = max(gon(q))
    else:
        suffix = (q, a[1:], b[1:], tuple(((i - 1, j - 1), w) for (i, j), w in c if i))
        lower = max(possible(suffix), default=-1)
    for K in range(max(lower, 0), 31):
        size = len(basis(len(a), q, K))
        if size and sum(ranks(x, q, K, 30)) == size:
            break
    else:
        raise AssertionError(tag)
    # Each accepted minor is certified by exact determinants, independently of
    # the sample used by pivot(). Retry only with a larger starting degree.
    for start in range(K, 31):
        try:
            r, t, _ = certificate(x, q, K, start) if q else (0, 0, 0)
            p, v, _ = certificate(x, q + 1, K, start)
        except AssertionError:
            continue
        break
    else:
        raise AssertionError(tag)
    assert p + r == size
    bad = set()
    for D in range(start):
        dim = len(basis(len(a), q, D))
        rank = sum(ranks(x, q, D, D))
        assert rank <= dim
        if rank < dim:
            bad.add(D)
    print(
        q,
        a,
        tuple(map(str, b)),
        c,
        "K",
        K,
        "ranks",
        r,
        p,
        "degrees",
        t,
        v,
        "start",
        start,
        "remaining",
        sorted(bad),
    )
    return bad


def positions():
    tags = set()
    offsets = set()
    bad = set()
    for b in range(5):
        for d in range(9 - b):
            for t, w, info in systems(4, b, d):
                tags.add(t)
                offsets.add((b, d, t, w))
                for D in possible(t):
                    m = D - w
                    if m >= 11:
                        bad.add((m, b, d))
    print(
        "Position systems, systems with degrees, remaining large-index triples",
        len(tags),
        len(offsets),
        len(bad),
    )
    assert len(tags) == 102 and len(bad) == 72
    return bad


def run(exe, cases):
    cases = sorted(cases)
    text = "".join(" ".join(map(str, c)) + "\n" for c in cases)
    out = subprocess.run(
        [str(exe)], input=text, capture_output=True, text=True, check=True
    )
    lines = out.stdout.splitlines()
    assert len(lines) == len(cases)
    bad = set()
    print("m b d w1 w2 w3 middle outgoing incoming difference")
    for c, line in zip(cases, lines, strict=True):
        *data, size, r, p, h = map(int, line.split())
        assert tuple(data) == c and size == r + p + h and h >= 0
        if h:
            bad.add(c[:2])
        print(line)
    return bad


def finite(bad):
    cases = {(m, b, d, 0, 0, 0) for m, b, d in bad}
    cases.update(
        (m, b, d, 0, 0, 0) for m in (8, 9, 10) for b in range(5) for d in range(9 - b)
    )
    with TemporaryDirectory() as tmp:
        exe = Path(tmp) / "ranks"
        subprocess.run(
            [
                os.environ.get("CXX", "c++"),
                "-std=c++20",
                "-O3",
                str(here / "mixed-positive-witt.cpp"),
                "-o",
                str(exe),
            ],
            check=True,
        )
        low = run(exe, cases)
        print("Remaining index and species pairs", sorted(low))
        assert low == {(8, 0), (8, 1), (9, 0), (9, 1), (10, 0)}
        relative = set()
        for m, b in low:
            for T in range(11, 2 * m - 3, 2):
                L = m - (T + 3) // 2
                W = T - 3 + b
                assert 1 <= L <= 3
                for w in comp(W, L):
                    if not w[0] or tuple(sorted(w)) != w:
                        continue
                    relative.add((m, b, 8 - b, *w, *([0] * (3 - L))))
        assert len(relative) == 23
        assert not run(exe, relative)
        print("All 23 relative tests are exact.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions are required.")
    finite(positions())
