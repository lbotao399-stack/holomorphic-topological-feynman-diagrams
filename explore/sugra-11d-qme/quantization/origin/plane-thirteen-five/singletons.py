"""Unmarked insertion on several alternating singleton positions at zero tails."""

import subprocess
from functools import cache
from itertools import combinations
from math import comb
from pathlib import Path
from runpy import run_path

src = Path(__file__).resolve().parents[1]
support = run_path(str(src / "plane-thirteen-six" / "support.py"))
lib = support["lib"]
prior = lib["prior"]
base = prior["base"]
single = prior["single"]
pair = prior["pair"]
add, sub, ins, rank = base["insert"], base["sub"], single["ins"], prior["rank"]
prof = support["prof"]


@cache
def exps(k, D, start=0):
    if D < k * start + comb(k, 2):
        return ()
    if k == 0:
        return ((),) if D == 0 else ()
    return tuple(
        (i, *v) for i in range(start, D + 1) for v in exps(k - 1, D - i, i + 1)
    )


def system(n, k, d, j):
    return prof((n,) + (1,) * k, (37,) + (0,) * k, (d,) + (0,) * k, 0, j, 0)


class Block:
    def __init__(self, n, k, d, j):
        self.n, self.k = n, k
        self.profile = system(n, k, d, j)
        self.q, self.D = self.profile.q, self.profile.D

        @cache
        def action(v, j):
            out = {}

            def unit(u, c):
                if len(set(u)) != k:
                    return
                sign = (-1) ** sum(i > l0 for i, l0 in combinations(u, 2))
                add(out, tuple(sorted(u)), sign * c)

            for i in range(k):
                x = list(v)
                x[i] += j
                unit(x, v[i] + n + k - 2 - j)
                for l0 in range(i + 1, k):
                    for a in range(1, j):
                        y = list(v)
                        y[i] += a
                        y[l0] += j - a
                        unit(y, 1)
            return out

        self.action = action

    def terms(self, q):
        for t in base["gon"](q):
            for x in exps(self.k, self.D - t):
                yield t, x

    def coefficient(self, row):
        out = {}
        for (w, x), a in row.items():
            for i, j in enumerate(w):
                for y, c in self.action(x, j).items():
                    add(out, (w[:i] + w[i + 1 :], y), a * c * (-1) ** i)
        return out

    def lift(self, row, q):
        v = {}
        for (t, x), a in row.items():
            for w, b in base["hom"](q, t)[0].items():
                add(v, (w, x), a * b)
        out = {}
        bd = {}
        while v:
            sub(out, v, 1)
            v, b = single["H"](self.coefficient(v))
            sub(bd, b, 1)
        return out, bd

    def project(self, row):
        out = {}
        while row:
            v, b = single["H"](row)
            sub(out, b, 1)
            row = self.coefficient(v)
        return out

    def check(self, row):
        bd = self.coefficient(row)
        for (w, x), a in row.items():
            for y, c in base["bracket"](w).items():
                add(bd, (y, x), a * c)
        assert not bd

    def boundaries(self, q):
        return [self.lift({v: 1}, q)[1] for v in self.terms(q)]

    def cycles(self, exe, prefix, rep):
        p = self.profile
        raw = list(self.terms(self.q))
        # All noncentral variables alternate. The second input specifies
        # only alternation, with every action coefficient passed separately.
        data = (
            prefix
            + " ".join(map(str, [self.k, self.k, p.q, rep, p.D, *p.a, *p.c]))
            + "\n"
        )
        lines = subprocess.check_output([exe], input=data, text=True).splitlines()
        assert int(lines[0].split()[0]) == len(raw)
        for line in lines[1:]:
            yield {w: c for w, c in zip(raw, map(int, line.split()), strict=True) if c}

    def insertion(self, row):
        out = {}
        n = self.n
        k = self.k - 1
        for (w, v), c in row.items():
            for i, x in enumerate(v):
                u = v[:i] + v[i + 1 :]
                for mask in range(1 << k):
                    index = n - 1 + x + mask.bit_count()
                    y, a = ins(index, w)
                    if not a:
                        continue
                    b = tuple(ui + 1 - (mask >> r & 1) for r, ui in enumerate(u))
                    if len(set(b)) != k:
                        continue
                    assert tuple(sorted(b)) == b
                    add(out, (y, b), c * a * (-1) ** (i + k + mask.bit_count()))
        return out


def check(n, k, d, exe, prefix):
    j = n + k + 8
    A = Block(n, k, d, j)
    B = Block(n, k + 1, d, j + 1)
    assert A.D - B.D == n + k - 1
    N = len(list(A.terms(A.q)))
    inc = A.boundaries(A.q + 1)
    ri = rank([x.copy() for x in inc])
    ro = rank(A.boundaries(A.q))
    r = N - ri - ro
    images = []
    if r:
        for w in B.cycles(exe, prefix, r + 2):
            x, bd = B.lift(w, B.q)
            assert not bd
            B.check(x)
            y = B.insertion(x)
            A.check(y)
            images.append(A.project(y))
    gain = rank(inc + images) - ri
    print(n, k, d, A.q, A.D, N, ri, ro, gain, r - gain, flush=True)
    return r, gain


def main():
    if not __debug__:
        raise RuntimeError("Assertions required")
    for weight in range(40):
        for q in range(7):
            base["hom"](q, weight)
        base["solve"].cache_clear()
        base["hom"].cache_clear()
    prefix = pair["operations"]()
    print("Positive Witt bracket through weight 39 and degrees zero to six over F251")
    # The two-block profile with neither block a singleton.
    count = 0
    for (n, _v, _d), p in support["facts"](5, 0, 13):
        if n != (3, 2):
            continue
        assert p.q == 5 and p.D <= 37
        pair["init"](5, 2, p.a[1])
        rows = [pair["lift"]({w: 1}, 5, 0)[1] for w in pair["terms"](5, p.D, 0, 0)]
        assert rank(rows) == len(rows)
        count += 1
    print("Exact triple-pair systems", count)
    assert count == 33
    # At degree thirteen on the target and on its proper refinements.
    J = [system(n, 6 - n, d, 13) for n in (3, 4) for d in range(comb(n - 1, 2) + 1)]
    assert all(p.q <= 3 and p.D < 40 for p in J)
    with lib["build"](support["eleven"] / "ranks.cpp") as exe:
        for p, (N, i, o) in lib["ranks"](exe, prefix, J).items():
            print("Preceding ordered", p.b, p.q, p.D, N, i, o)
            assert N == i + o
    print("n k d q D dim in out insertion-gain kernel-upper")
    with lib["build"](src / "plane-witt-pair.cpp") as exe:
        for d in (0, 1):
            R = check(3, 1, d, exe, prefix)
            S = check(3, 2, d, exe, prefix)
            assert R[0] == R[1] == S[0] - S[1] == 1 - d
        for d in range(4):
            r, g = check(4, 1, d, exe, prefix)
            assert r == g == int(d == 1)


if __name__ == "__main__":
    main()
