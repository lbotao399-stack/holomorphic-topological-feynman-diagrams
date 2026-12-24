"""Singleton gains and the final multiplicity bounds at plane weight 74."""

from collections import Counter
from pathlib import Path
from runpy import run_path
from tempfile import TemporaryDirectory

src = Path(__file__).resolve().parents[1]
cp = run_path(str(src / "plane-thirteen-tail" / "comparison.py"))
tr = cp["tr"]
Block = tr["Block"]
rank = tr["rank"]
upper = cp["upper"]
vertical = tr["vertical"]
base = tr["base"]
lib = cp["lib"]
support = cp["support"]
z = lib["prior"]
chars = cp["split"]["chars"]
f = chars["forms"]


def gain(n, k, s, d, j, path, prefix, v=0):
    A = Block(n, k, s, d, j, v)
    B = Block(n, k + 1, s, d, j + 1, v)
    assert B.q == A.q - 1 and A.q >= 0
    N, i, o = upper(A)
    r = N - i - o
    images = []
    if B.q >= 0 and r:
        inc = [vertical(A, {w: 1}, A.q + 1) for w in A.terms(A.q + 1)]
        exe = tr["selector"](path, B.k, B.extra) if B.q > 0 else None
        for w in B.cycles(exe, prefix, r + 3):
            x, bd = B.lift(w, B.q)
            assert not bd
            B.check(x)
            y = B.insertion(x)
            A.check(y)
            proj = A.project(y)
            assert not vertical(A, proj, A.q)
            images.append(proj)
        g = rank(inc + images) - i
    else:
        g = 0
    assert 0 <= g <= r
    print(n, k, s, d, j, v, A.q, A.D, N, i, o, r, g, r - g, flush=True)
    return r, g


def maps(path, prefix):
    print("n k s d j v q D dim in out upper gain remainder")
    results = Counter()
    for s in (4, 5):
        e = 37 + s
        if s == 5:
            # The three-center target with a pair.
            assert gain(2, 0, s, 0, 11, path, prefix) == (3, 3)
            assert gain(2, 1, s, 0, 12, path, prefix) == (6, 3)
            assert upper(Block(2, 2, s, 0, 13)) == (46, 43, 0)
            for v in range(2, 22, 2):
                assert gain(2, 0, s, 0, 13, path, prefix, v) == (2, 1)
                results[4, s] += 1
        for d in range(2):
            n, i, o = upper(Block(3, 2, s, d, 13)) if s == 4 else (0, 0, 0)
            assert n == i + o
            r, g = gain(3, 1, s, d, 13, path, prefix)
            incoming = gain(3, 0, s, d, 12, path, prefix)[1] if s == 5 else 0
            assert r - g - incoming == 1
            results[4, s] += f(e - 3 - 2 * d)
        for d in range(4):
            r, g = gain(4, 1, s, d, 13, path, prefix)
            incoming = gain(4, 0, s, d, 12, path, prefix)[1]
            assert r - g - incoming == int(s == 4 and d in (0, 1))
            results[5, s, "41"] += (r - g - incoming) * chars["one"](4, d, e)
        for d in range(2):
            for v in range(2, e - 2 - 2 * d, 2):
                count = f(e - v - 3 - 2 * d)
                if count:
                    r, g = gain(3, 0, s, d, 13, path, prefix, v)
                    assert r - g == (2 if d == 0 and s == 4 else 1)
                    results[5, s, "32"] += count * (r - g)
        for d in range(7):
            n, i, o = upper(Block(5, 0, s, d, 12))
            assert n == i + o
            r, g = gain(5, 0, s, d, 13, path, prefix)
            if s == 4:
                assert r - g == int(d == 2)
                n, i, o = upper(Block(5, 1, s, d, 13))
                assert n - i - o == int(d < 2)
                results[5, s, "collision and 51"] += (r - g + n - i - o) * [
                    50,
                    152,
                    324,
                    411,
                    348,
                    208,
                    53,
                ][d]
            else:
                assert r - g == int(d >= 4)
                results[5, s, "collision"] += (r - g) * [
                    53,
                    164,
                    354,
                    455,
                    384,
                    228,
                    60,
                ][d]
    return results


def six(path, prefix):
    results = Counter()
    exe0 = tr["selector"](path, 0, 0)
    profiles = list(support["facts"](6, 4, 13))
    with lib["build"](support["eleven"] / "ranks.cpp") as exe:
        ranks = lib["ranks"](exe, prefix, sorted({p for _, p in profiles}))
    seen = set()
    print("shape degrees internal q D dim in out copies gain")
    for (n, v, d), p in profiles:
        N, i, o = ranks[p]
        r = N - i - o
        if not r:
            continue
        if len(n) == 1:
            g = z["gain"](p, (N, i, o), exe0, prefix)
            assert r == 1 and g == int(d[0] >= 5) and 1 <= d[0] <= 6
            count = [9, 50, 294, 818, 1482, 1851, 1833][d[0]]
            key = "collision"
        elif n == (5, 1):
            assert r == 1 and d[0] <= 3
            continue
        elif n == (4, 2):
            assert r == 1 and d[0] <= 3
            count = chars["one"](4, d[0], v[0])
            assert count >= 0
            key = "42"
            g = 0
        else:
            assert n == (3, 3) and r == 1 and sum(d) <= 2
            label = tuple(sorted(zip(v, d, strict=True)))
            if label in seen:
                continue
            seen.add(label)
            count = f(v[0] - 3 - 2 * d[0]) * f(v[1] - 3 - 2 * d[1])
            assert v[0] != v[1]
            key = "33"
            g = 0
        print(n, v, d, p.q, p.D, N, i, o, count, g)
        results[6, 4, key] += count * (r - g)
    for d in range(11):
        A = Block(6, 0, 5, d, 13)
        N, i, o = upper(A)
        assert N - i - o == int(d == 6)
    results[6, 5, "collision"] = 2085
    return results


def main():
    if not __debug__:
        raise RuntimeError("Assertions required")
    for k in range(31):
        for q in range(6):
            base["hom"](q, k)
        base["solve"].cache_clear()
        base["hom"].cache_clear()
    prefix = tr["old"]["pair"]["operations"]()
    with TemporaryDirectory() as tmp:
        results = maps(Path(tmp), prefix)
        results.update(six(Path(tmp), prefix))
        print("bounds")
        for k, r in sorted(results.items()):
            print(*k, r)
        for s in (4, 5):
            print("tails", s, sum(r for k, r in results.items() if k[1] == s))
        assert sum(results.values()) == 7364
        print("total before the two-transverse bracket", sum(results.values()))
        print("total after the two-transverse bracket", sum(results.values()) - 26)


if __name__ == "__main__":
    main()
