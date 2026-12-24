"""Preceding ranks, the extra order-one test and the two-center cokernel."""

import subprocess
from pathlib import Path
from runpy import run_path
from tempfile import TemporaryDirectory

here = Path(__file__).resolve().parent
tr = run_path(str(here / "transfer.py"))
src = tr["src"]
old = tr["old"]
base = old["base"]
support = old["support"]
lib = old["lib"]
prof = old["prof"]
Block = tr["Block"]
rank = tr["rank"]
vertical = tr["vertical"]
split = run_path(str(src / "plane-thirteen-five" / "split.py"))


def split_tests():
    f = split["chars"]["forms"]
    one = split["chars"]["one"]
    print(
        "e d pair and singletons, triple and singletons, two pairs and singleton, four plus one, three plus two, rank, deficit"
    )
    for e in range(38, 41):
        for d in range(4):
            tri = (d // 2 + 1) * f(e - 3) + ((d + 1) // 2) * f(e - 5)
            pairs = (
                0
                if e % 2
                else ((e - 2) // 4) * (d + 1) + int(e % 4 == 0) * (d // 2 + 1)
            )
            pair = 0 if e % 2 else [1, 1, 2, 3][d]
            four = sum(one(4, i, e) for i in range(d + 1))
            tp = sum(
                f(e - 2 * k - i)
                for k in range(1, e // 2 + 1)
                for i in (3, 5)
                if i <= 3 + 2 * d
            )
            A = split["samples"](5, d, {1: 170, 2: 170})(e)
            r = split["rank"](A)
            q = tri + pairs + pair + four + tp - r
            assert q == ([9, 18, 9, 0][d] if e == 39 else 0)
            print(e, d, pair, tri, pairs, four, tp, r, q, flush=True)


def antecedents(s):
    for n, k, d in [(3, 1, 0), (3, 1, 1)] + [(4, 0, d) for d in range(4)]:
        yield Block(n, k, s, d, 13)
    if s != 2:
        for v in range(2, (37 + s) // 2 + 1, 2):
            yield Block(2, 0, s, 0, 13, v)
        if s == 1:
            yield Block(2, 2, s, 0, 13)
        if s == 3:
            yield Block(2, 3, s, 0, 13)
            yield Block(2, 1, s, 0, 13)
    if s == 1:
        for d in range(7):
            yield Block(5, 0, s, d, 13)


def upper(A):
    P = A.profile
    raw = list(A.terms(P.q))
    n = len(raw)
    if not n:
        return 0, 0, 0
    i = rank(vertical(A, {w: 1}, P.q + 1) for w in A.terms(P.q + 1))
    o = rank(vertical(A, {w: 1}, P.q) for w in raw)
    return n, i, o


def gain(n, k, d, j, prefix, path, count, s=3):
    A = Block(n, k, s, d, j)
    B = Block(n, k + 1, s, d, j + 1)
    N, i, o = upper(A)
    inc = [vertical(A, {w: 1}, A.q + 1) for w in A.terms(A.q + 1)]
    assert rank([x.copy() for x in inc]) == i
    images = []
    exe = tr["selector"](path, B.k, 0)
    for w in B.cycles(exe, prefix, count + 3):
        x, bd = B.lift(w, B.q)
        assert not bd
        B.check(x)
        f = tr["project"](A, B, w)
        if not images:
            y = B.insertion(x)
            A.check(y)
            assert f == A.project(y)
        assert not vertical(A, f, A.q)
        images.append(f)
    g = rank(inc + images) - i
    print("additional", n, k, s, d, j, A.q, A.D, N, i, o, g, N - i - o - g, flush=True)
    assert g == count


def main():
    if not __debug__:
        raise RuntimeError("Assertions required")
    split_tests()
    for w in range(39):
        for q in range(7):
            base["hom"](q, w)
        base["solve"].cache_clear()
        base["hom"].cache_clear()
    prefix = old["pair"]["operations"]()
    print("Positive Witt bracket through weight 38 and degrees zero to six")
    with lib["build"](support["eleven"] / "ranks.cpp") as exe:
        for s in (1, 2, 3):
            P = [p for b in (3, 4, 5) for p in support["free"](6, 13, s, 0, b)]
            assert all(p.q <= 2 and p.D <= 38 for p in P)

            def ranks(P):
                # Only noncentral coefficients enter the translated action.
                P = sorted(P)
                data = prefix + "".join(
                    " ".join(map(str, (len(p.a), p.s, p.q, p.D, 0, *p.a[1:], *p.c)))
                    + "\n"
                    for p in P
                )
                rows = subprocess.check_output(
                    [exe], input=data, text=True
                ).splitlines()
                return {
                    p: tuple(map(int, row.split()))
                    for p, row in zip(P, rows, strict=True)
                }

            print("six-label preceding", s, len(P), flush=True)
            for b in (3, 4, 5):
                Q = {p for p in P if p.b == b}
                if Q:
                    support["exact"](Q, ranks)
            for A in antecedents(s):
                n, i, o = upper(A)
                p = A.profile
                print("earlier", s, p.m, p.b, p.q, p.D, p.a[0], n, i, o, flush=True)
                assert n - i - o == int(
                    s == 3 and p.m == 4 and p.b == 2 and p.a[1] == 2 and p.D == 27
                )
        for d in range(7):
            A = Block(5, 1, 2, d, 12)
            n, i, o = upper(A)
            assert n == i + o
            print("quotient preceding", d, A.q, A.D, n, i, o)
        for d in range(4, 7):
            A = Block(5, 0, 3, d, 12)
            n, i, o = upper(A)
            assert n == i + o
            print("quotient", d, A.q, A.D, n, i, o)
    with TemporaryDirectory() as tmp:
        gain(2, 1, 0, 12, prefix, Path(tmp), 9)
        gain(2, 2, 0, 13, prefix, Path(tmp), 13)
        gain(3, 1, 1, 13, prefix, Path(tmp), 1)
        gain(3, 0, 1, 12, prefix, Path(tmp), 1, s=6)
        for n, k, d in [(3, 0, 0), (3, 0, 1), (3, 1, 0), (3, 1, 1)]:
            A = Block(n, k, 6, d, 13)
            N, i, o = upper(A)
            print("six tails", n, k, d, A.q, A.D, N, i, o)
            assert N - i - o == int(k == 1 and d == 1)


if __name__ == "__main__":
    main()
