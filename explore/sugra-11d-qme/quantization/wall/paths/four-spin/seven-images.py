"""Point supports for gauge degrees nineteen and twenty-three at seven vectors."""

import sys
from contextlib import chdir
from importlib import import_module
from pathlib import Path
from tempfile import TemporaryDirectory

assert __debug__
p = (
    Path(sys.argv.pop()).resolve()
    if len(sys.argv) == 2
    else Path(__file__).resolve().parent
)
sys.path.insert(0, str(p.parent / "spin-eleven"))
f = import_module("first")
s = import_module("secondary_bounds")
tr = f.tr
paths = import_module("paths")
projected = import_module("projected")


def first(grade):
    groups = {}
    for k in (0, 1):
        for j in range(4):
            for two in range(4):
                for four in range(2):
                    e0 = 2 + grade - 2 * two - 4 * four - j + k
                    budget = e0 + grade - j - 7
                    if budget < 0:
                        continue
                    for e in range(2 * budget + 1):
                        for ks, i1, i2 in f.marks(e):
                            H = budget - e - len(ks) + i1 + i2
                            L = 5 - grade - k - len(ks) + i1
                            for alpha, b in f.kostant(18, H, e0 - e, L):
                                delta = 2 * L - b + i2 - i1
                                if (-1) ** k * delta > 0:
                                    continue
                                for w in f.pieri(alpha, ks):
                                    if f.fits(w, 7, two, four):
                                        groups.setdefault((two, four), set()).add(w)
    return groups


def artificial():
    U = set()
    for i in (0, 1):
        for ks, tau, i1, i2 in f.paths(2 + i):
            n = (34 + tau - i1 - i2) // 2
            for a in range(6):
                for b in range(6):
                    c = n - a - b
                    v = 18 - i2 - b - 2 * c
                    if not 0 <= c <= 5 or v < 0:
                        continue
                    for u in range(19):
                        t = u + v + tau - 1
                        if t < 0 or (i == 1 and t > 1):
                            continue
                        assert 2 * a + b + u + i1 == 17 + t
                        cols = ks + (a, b, c)
                        for base in f.pieri((0,) * 5, cols):
                            for q in f.grow(base, v, 18):
                                for w in f.grow(q, u, 18):
                                    U.update(
                                        z
                                        for z in f.grow(w, None, 18)
                                        if (sum(z) - sum(w)) % 2 == 0
                                    )
    return U


def test(name, N, W, cy=()):
    tr.dual = lambda w: tuple(N - x for x in reversed(w))
    assert not tr.targets(f.H, 7, cy) & W
    V = {v for w in W for v in tr.append(w, cy, 7) if v[0] <= N + 7}
    new = set()
    lost = set()
    for v in V:
        a, b, c, d, e = y = tr.dual(v)
        assert a <= 12
        P = sum(max(0, x) for x in y)
        if sum(y) < 7 or P - sum(y) > 7:
            continue
        if c >= 5 or e >= 3 or c == 4 and b >= 6:
            continue
        if d >= 3 and P >= 15:
            new.add(y)
        else:
            lost.add(v)
    print(name, cy, len(W), len(V), len(new), len(lost))
    if lost:
        assert N == 12 and not cy
    return lost


def spin():
    for grade in (3, 5):
        for (two, four), W in sorted(first(grade).items()):
            test("first" + str(grade), 11, W, (2,) * two + (4,) * four)
    test("negative", 11, artificial())
    for m in (1, 3, 5):
        V = {
            z
            for x, r, w in s.support(19, m, 7, (0,), False)
            for z in f.grow(w, None, 18)
        }
        test("second" + str(m), 11, V)
    for two in (0, 1):
        U = set()
        for x, b, c in ((4, 5, 0), (5, 3, 1), (5, 4, 0)):
            if x + 3 * b + 5 * c + 2 * two != 19:
                continue
            for w in f.pieri((0,) * 5, (x,) + (3,) * b + (5,) * c):
                U.update(
                    z
                    for z in f.grow(w, None, 18)
                    if sum(z) - sum(w) >= 4 and (sum(z) - sum(w)) % 2 == 0
                )
        test("high", 11, U, (2,) * two)


def pure():
    missing = set()
    for q, cy in [(23, ()), (21, (2,)), (19, (4,)), (19, (2, 2))]:
        missing.update(test("pure" + str(q), 12, tr.generators(q, 7), cy))
    with TemporaryDirectory() as tmp, chdir(tmp):
        projected.compile_rows(Path(tmp) / "rows.so")
        rows = [paths.run(23, w) for w in sorted(missing)]
        print("total", 23, *map(sum, zip(*rows)))


if __name__ == "__main__":
    spin()
    pure()
