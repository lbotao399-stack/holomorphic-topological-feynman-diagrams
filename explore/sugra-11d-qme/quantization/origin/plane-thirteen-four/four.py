"""Singleton alternation, leading marked ranks and degree-twelve incoming classes."""

import os
import shlex
import subprocess
from collections import Counter
from math import comb
from pathlib import Path
from runpy import run_path
from tempfile import TemporaryDirectory

src = Path(__file__).resolve().parents[1]
eleven = src / "plane-eleven"
lib = run_path(str(eleven / "common.py"))
prior = lib["prior"]
profiles = lib["profiles"]


def singletons(prefix):
    # The center is the pair and variables 0,1 are the two singletons.
    core = (src / "plane-witt.cpp").read_text().split("int main()")[0]
    a = "i > R - T ?"
    b = "for (int i = R - T; i < R; ++i)"
    assert core.count(a) == core.count(b) == 1
    core = core.replace(a, "(i == 1 || i > R - T) ?").replace(
        b,
        """
          if (b[0] == b[1]) return;
          if (b[0] > b[1]) {
            swap(b[0], b[1]);
            w = -w;
          }
          """
        + b,
    )
    P = [p for p, v in profiles(37, 4, 13) if p.b == 3 and p.s in (3, 5)]
    assert len(P) == 2 and all(p.a[1:3] == (2, 2) for p in P)
    with TemporaryDirectory() as path:
        cpp = Path(path) / "rank.cpp"
        exe = cpp.with_suffix("")
        cpp.write_text(core + (eleven / "ranks.cpp").read_text())
        subprocess.run(
            [
                *shlex.split(os.environ.get("CXX", "c++")),
                "-O3",
                "-std=c++20",
                str(cpp),
                "-o",
                str(exe),
            ],
            check=True,
        )
        output = lib["ranks"](exe, prefix, P)
    result = Counter()
    for p, (n, i, o) in sorted(output.items()):
        result[p.s] += n - i - o
        print("singleton exchange", p.s, p.q, p.D, n, i, o, n - i - o)
    assert result == {3: 22, 5: 3}
    return result


def jobs(m, j, start, h=0):
    for p, v in profiles(37, m, j, start, h):
        if p.D >= comb(p.s, 2) + p.q * (3 * p.q - 1) // 2:
            yield p, v


def main():
    if not __debug__:
        raise RuntimeError("Assertions required")
    base = prior["base"]
    for k in range(28):
        for q in range(6):
            base["hom"](q, k)
        base["solve"].cache_clear()
    prefix = prior["pair"]["operations"]()
    four = singletons(prefix)
    ordinary = {p: v for p, v in jobs(4, 13, 3) if p.b == 2}
    sources = dict(jobs(3, 12, 5))
    preceding = [p for p, v in jobs(3, 11, 5)]
    preceding += [p for p, v in jobs(3, 12, 6, 1)]
    preceding += [p for p, v in jobs(4, 13, 6, 1) if p.s > 6 or p.b >= 2]
    allp = sorted(
        set(ordinary)
        | set(preceding)
        | {p._replace(j=p.j + q - p.q) for p in sources for q in range(4)}
    )
    assert all(p.D - comb(p.s, 2) <= 27 and p.q <= 3 for p in allp)
    with lib["build"](eleven / "ranks.cpp") as exe:
        ranks = lib["ranks"](exe, prefix, allp)
    for p in sorted(preceding):
        n, i, o = ranks[p]
        assert n == i + o
        print("preceding", p.m, p.mark, p.b, p.s, p.q, p.D, n, i, o)
    print("Euler dimensions at m=3")
    for p in sorted(sources):
        dims = []
        assert p.D - comb(p.s, 2) < 22
        for q in range(4):
            n, i, o = ranks[p._replace(j=p.j + q - p.q)]
            assert q == p.q or n == i + o
            dims.append(n)
        n, i, o = ranks[p]
        assert sum((-1) ** (q + p.q) * d for q, d in enumerate(dims)) == n - i - o
        print(p.b, p.s, p.q, p.D, *dims, n - i - o, sources[p])
    print("m b s q D last-a n incoming outgoing gain copies")
    outgoing = 0
    incoming = 0
    with lib["build"](src / "plane-witt-pair.cpp") as exe:
        for p, v in sorted((sources | ordinary).items()):
            n, i, o = ranks[p]
            bound = n - i - o
            if not bound:
                continue
            gain = 0
            if p.m == 3 or p.s == 5:
                gain = prior["gain"](p, (n, i, o), exe, prefix)
                assert 0 <= gain <= bound
                print(
                    p.m, p.b, p.s, p.q, p.D, p.a[p.b - 1], n, i, o, gain, v, flush=True
                )
            if p.m == 3:
                incoming += v * gain
            else:
                four[p.s] += v * bound
                outgoing += v * gain
    print("m4 upper by tails", sorted(four.items()))
    print(
        "m4 upper, outgoing lower, incoming lower, remainder upper",
        sum(four.values()),
        outgoing,
        incoming,
        sum(four.values()) - outgoing - incoming,
    )
    assert (sum(four.values()), outgoing, incoming) == (139, 16, 23)


if __name__ == "__main__":
    main()
