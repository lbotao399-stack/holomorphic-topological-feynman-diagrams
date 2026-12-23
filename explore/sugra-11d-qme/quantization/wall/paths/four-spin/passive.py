"""Relative point transport with arbitrary linear tensor coefficients, h=2..4.
See passive.md. Uses the existing bracket tests in spin-three and pairrank.
"""

from collections import Counter
from itertools import combinations, combinations_with_replacement
from math import comb
from pathlib import Path
from runpy import run_path
from tempfile import TemporaryDirectory

here = Path(__file__).resolve().parent
paths = here.parent
wall = paths.parent
three = run_path(str(paths / "spin-three.py"))
spin = three["spin"]
pr = three["pairrank"]
quadratic_weights = run_path(str(here / "pairs.py"))["quadratic_weights"]
assert __debug__


def weights(h):
    assert h in (3, 4)
    for w in combinations_with_replacement(range(-h, 10), 5):
        a = w[::-1]
        if sum(a) <= h or sum(-x for x in a if x < 0) > h or sum(x > 0 for x in a) > h:
            continue
        if a[h - 1] >= 2 or a[h - 2] >= 3 or (h == 4 and a[1] >= 5):
            continue
        yield a


def dims(h):
    shifts = pr.shifts(h)
    return {a: d for a in sorted(weights(h)) if (d := pr.size(a, shifts, h))}


def tableau_test(tmp, src, dims, columns, h):
    data = []
    for a, d in dims.items():
        for m in (h - 1, h):
            cols = list(columns(a, m))
            data.append(f"{m} {len(cols)} {d}")
            data.extend(cols)
    (out,) = spin.run(tmp, src, [([], "\n".join(data) + "\n")])
    assert len(out) == 2 * len(dims)
    total = 0
    for j, d in enumerate(dims.values()):
        n, c, r = map(int, out[2 * j].split())
        m, b, s = map(int, out[2 * j + 1].split())
        assert (n, m) == (h - 1, h) and 0 <= r <= c and 0 <= s <= b and r + s == d
        total += r
    print(
        "tableaux h, sectors, dimension, incoming, outgoing",
        h,
        len(dims),
        sum(dims.values()),
        total,
        sum(dims.values()) - total,
    )


def graph_test(tmp, dims):
    tasks = {}
    for a, d in dims.items():
        pos = tuple(x for x in a if x > 0)
        neg = tuple(-x for x in a[::-1] if x < 0)
        assert len(neg) <= 2
        k = pos + (0,) * (4 - len(pos)) + neg + (0,) * (2 - len(neg))
        tasks[k] = d
    assert len(tasks) == len(dims)
    src = (wall / "pairrank.cpp").read_text()
    marker = "mode <= (e2 > 0)"
    assert src.count(marker) == 1
    extended = tmp / "four.cpp"
    extended.write_text(src.replace(marker, "mode <= (e2 > 0 || (N == 4 && e1 > 0))"))
    lines = "".join(" ".join(map(str, k + (d,))) + "\n" for k, d in tasks.items())
    (out,) = spin.run(tmp, extended, [([], lines)])
    total = 0
    for line in out:
        *k, d, r, s, z = map(int, line.split())
        assert tasks.pop(tuple(k)) == d and r >= 0 and s >= 0 and r + s == d and z == 0
        total += r
    assert not tasks
    print(
        "graphs h, sectors, dimension, incoming, outgoing",
        4,
        len(dims),
        sum(dims.values()),
        total,
        sum(dims.values()) - total,
    )


def extend(s):
    for a, b in [
        ("Frame = array<Vec, 4>", "Frame = array<Vec, 5>"),
        ("for (int k = 3; k >= 0;", "for (int k = 4; k >= 0;"),
        ("Poly values[32]", "Poly values[48]"),
        ("int M[4][4]", "int M[5][5]"),
        ("array<int, 4> perm = {0, 1, 2, 3}", "array<int, 5> perm = {0, 1, 2, 3, 4}"),
        ("8 + mask", "16 + mask"),
        ("16 + 3 * h + l", "32 + 4 * h + l"),
        ("array<int, 3> m", "array<int, 4> m"),
    ]:
        assert s.count(a) == 1
        s = s.replace(a, b)
    return s


def lastcols(a, n):
    neg = tuple(-x for x in a[::-1] if x < 0)
    if n == 3 and sum(neg) > 3:
        return
    if neg == (1, 1, 1, 1):
        cols = [31]
    elif neg == (2, 1, 1):
        cols = [23, 24]
    else:
        assert neg == (1, 1, 1)
        cols = [23] if n == 3 else [23, 44]
    sizes = [1 if 44 in cols else 0] + [0] * (n - 1)

    def visit(j, prev):
        if j == a[0]:
            if min(sizes) >= 2:
                yield " ".join(map(str, (*sizes, len(cols), *cols)))
            return
        for c in combinations(range(n), sum(x > j for x in a)):
            if any(i > k for i, k in zip(prev, c)):
                continue
            cols.append(sum(1 << i for i in c))
            for i in c:
                sizes[i] += 1
            yield from visit(j + 1, c)
            for i in c:
                sizes[i] -= 1
            cols.pop()

    yield from visit(0, ())


def diagonal(top):
    weights = [Counter() for _ in range(top + 1)]
    weights[0][(0,) * 5] = 1
    for a, m in quadratic_weights().items():
        for i in range(top, 0, -1):
            for j in range(1, min(i, m) + 1):
                for b, f in weights[i - j].items():
                    weights[i][tuple(y + j * x for x, y in zip(a, b))] += comb(m, j) * f
    ss = {k: pr.shifts(k) for k in range(1, top + 1)}
    for h in range(2, top + 1):
        assert sum(weights[h].values()) == comb(70, h)
        out = {}
        for z in weights[h]:
            if z != tuple(sorted(z, reverse=True)):
                continue
            a = tuple(x - h for x in z)
            d = sum((-1) ** (h - k) * pr.size(a, ss[k], k) for k in range(1, h + 1))
            assert a[0] <= 9 and d >= 0
            if d:
                out[tuple(9 - v for v in reversed(a))] = d
        print("h, types, multiplicity", h, len(out), sum(out.values()))
        for mu, d in sorted(out.items()):
            print(h, *mu, d)


if __name__ == "__main__":
    with TemporaryDirectory() as folder:
        tmp = Path(folder)
        tableau_test(tmp, paths / "spin-three.cpp", dims(3), three["columns"], 3)
        main = {}
        extra = {}
        for a, d in dims(4).items():
            (main if sum(x < 0 for x in a) <= 2 else extra)[a] = d
        graph_test(tmp, main)
        src = tmp / "extra.cpp"
        src.write_text(extend((paths / "spin-three.cpp").read_text()))
        tableau_test(tmp, src, extra, lastcols, 4)
    print("rows below are h, five passive rows, multiplicity")
    diagonal(5)
