"""Direct insertion at a singleton, followed by the marked test."""

import subprocess
from collections import Counter
from itertools import combinations
from pathlib import Path
from runpy import run_path

suite = run_path(str(Path(__file__).with_name("support.py")))
src = suite["src"]
lib = suite["lib"]
z = lib["prior"]
prof = suite["prof"]
facts = suite["facts"]


def one(m, d, s, j):
    return prof((m,), (37 + s,), (d,), s, j, 0)


def singleton(s, d, j):
    return prof((5, 1), (37 + s, 0), (d, 0), s, j, 0)


def get_mark(p, f):
    n = (p.m - f, f)
    s = p.s
    a = (*p.a[:2], 3) + (0,) * (s + 1)
    c = tuple(
        n[i] * n[t] if t < 2 else n[i] if i < 2 and t > 2 else 0
        for i, t in combinations(range(4 + s), 2)
    )
    return p._replace(a=a, c=c, s=s + 1, j=p.j + 1, mark=1)


def newgain(p, v, f, ex, prefix):
    alg = z["pair"]
    alg["init"](p.m, f, p.a[1])
    rank = z["rank"]
    terms, lift = alg["terms"], alg["lift"]
    q, D, s = p.q, p.D, p.s
    n, ri, ro = v
    orig = list(terms(q, D, s, 0))
    assert n == len(orig)
    incoming = [lift({w: 1}, q + 1, 0)[1] for w in terms(q + 1, D, s, 0)]
    assert rank([w.copy() for w in incoming]) == ri
    assert rank(lift({w: 1}, q, 0)[1] for w in orig) == ro
    h = get_mark(p, f)
    cells = list(terms(h.q, h.D, h.s, 1))
    images = []
    if h.q:
        data = (
            prefix
            + " ".join(
                map(str, [len(h.a) - 1, h.s, h.q, n - ri - ro + 1, h.D, *h.a, *h.c])
            )
            + "\n"
        )
        lines = subprocess.check_output([ex], input=data, text=True).splitlines()
        assert int(lines[0].split()[0]) == len(cells)
        cand = [
            {u: c for u, c in zip(cells, map(int, line.split()), strict=True) if c}
            for line in lines[1:]
        ]
    else:
        cand = [{u: 1} for u in cells]
    for w in cand:
        x, r = lift(w, h.q, 1)
        assert not r
        alg["check_cycle"](x, 1)
        y = alg["mark"](x)
        alg["check_cycle"](y, 0)
        images.append(alg["project"](y, 0))
    return rank(incoming + images) - ri


def insertion(row, m, o):
    sub = o["insert"]
    ins = o["ins"]
    out = {}
    for (w, t), z in row.items():
        x, *u = t
        for mask in range(1 << len(u)):
            k = m - 1 + x + mask.bit_count()
            wf, a = ins(k, w)
            if not a:
                continue
            v = tuple(ui + 1 - (mask >> i & 1) for i, ui in enumerate(u))
            if len(set(v)) < len(v):
                continue
            sub(out, (wf, v), z * a * (-1) ** mask.bit_count())
    return out


def gain(s, d, j, prefix, exe):
    u = one(5, d, s, j)
    v = singleton(s, d, j + 1)
    assert v.D + 4 + s == u.D and v.q + 1 == u.q
    U = z["algebra"](u)
    V = z["algebra"](v)
    rank = z["rank"]
    terms = U["terms"]
    lift = U["lift"]
    n = len(list(terms(u.q, u.D, s, 0)))
    inc = [lift({w: 1}, u.q + 1, 0)[1] for w in terms(u.q + 1, u.D, s, 0)]
    ri = rank([r.copy() for r in inc])
    ro = rank(lift({w: 1}, u.q, 0)[1] for w in terms(u.q, u.D, s, 0))
    rep = n - ri - ro + 1
    raw = list(V["terms"](v.q, v.D, s, 0))
    data = (
        prefix + " ".join(map(str, [len(v.a) - 1, s, v.q, rep, v.D, *v.a, *v.c])) + "\n"
    )
    lines = subprocess.check_output([exe], input=data, text=True).splitlines()
    assert int(lines[0].split()[0]) == len(raw)
    images = []
    for line in lines[1:]:
        vec = {w: c for w, c in zip(raw, map(int, line.split()), strict=True) if c}
        p, r = V["lift"](vec, v.q, 0)
        assert not r
        V["check_cycle"](p, 0)
        y = insertion(p, 5, U)
        U["check_cycle"](y, 0)
        images.append(U["project"](y, 0))
    return n, ri, ro, rank(inc + images) - ri


def run(rank, exe, prefix):
    print(
        "s positions positive-degree D first-a second-a dimension incoming outgoing marked-gain"
    )
    for s in range(4):
        initial = {p: n[-1] for (n, _, _), p in facts(6, s, 13)}
        preceding = {p for _, p in facts(6, s + 1, 13, 1)}
        L = [one(5, d, s, j) for d in range(7) for j in (12, 13)]
        V = [singleton(s, d, j) for d in range(7) for j in (12, 13)]
        ranks = rank(set(initial) | preceding | set(L) | set(V))
        assert all(ranks[p][0] == sum(ranks[p][1:]) for p in preceding)
        print(
            "systems",
            s,
            "ordinary",
            len(initial),
            "preceding marked",
            len(preceding),
            flush=True,
        )
        if s < 3:
            assert all(
                get_mark(p, f)._replace(j=13) in preceding
                for p, f in initial.items()
                if p.b == 2
            )
        remaining = Counter()
        for p, f in sorted(initial.items()):
            n, i, o = ranks[p]
            if n == i + o:
                continue
            g = (
                z["gain"](p, (n, i, o), exe, prefix)
                if p.b == 1
                else newgain(p, (n, i, o), f, exe, prefix)
            )
            print(s, p.b, p.q, p.D, p.a[0], p.a[p.b - 1], n, i, o, g, flush=True)
            assert 0 <= g <= n - i - o
            if p.b == 1:
                d = p.D - 34 + 6 * s
                assert n - i - o - g == ({0: 2, 1: 1}.get(d, 0) if s == 3 else 0)
            elif f == 1:
                d = p.D - 33 + 6 * s
                remaining[d] = n - i - o - g
            else:
                assert g == n - i - o
        print("s d source-degree source-D dimension incoming outgoing insertion-gain")
        for p in L:
            d = p.D - 37 + 5 * s
            n, i, o = ranks[p]
            if n == i + o:
                continue
            v = singleton(s, d, p.j)
            assert ranks[v][0] == sum(ranks[v][1:])
            dim, ri, ro, h = gain(s, d, p.j, prefix, exe)
            print(s, d, p.j, p.D, dim, ri, ro, h, flush=True)
            assert (dim, ri, ro) == (n, i, o)
            assert h == n - i - o
            if p.j == 12:
                remaining[d] -= h
        assert not any(remaining.values())
        print("singleton middle exact at", s, flush=True)


def main():
    if not __debug__:
        raise RuntimeError("Assertions required")
    base = z["base"]
    for k in range(45):
        for q in range(7):
            base["hom"](q, k)
        base["solve"].cache_clear()
        base["hom"].cache_clear()
    print(
        "Positive Witt bracket through weight 44 and degrees zero to six at 251",
        flush=True,
    )
    prefix = z["pair"]["operations"]()
    with (
        lib["build"](suite["eleven"] / "ranks.cpp") as rexe,
        lib["build"](src / "plane-witt-pair.cpp") as exe,
    ):

        def rank(P):
            assert all(p.q <= 6 and p.D <= 44 for p in P)
            ranks = lib["ranks"](rexe, prefix, sorted(P))
            for p in sorted(P):
                # The compiled transfer ends in degree four. Supply the
                # fifth differential by the original bracket contraction.
                if p.D < 35 or p.q not in (4, 5):
                    continue
                assert not p.mark and p.b <= 2
                if p.b == 1:
                    alg = z["algebra"](p)
                else:
                    alg = z["pair"]
                    alg["init"](p.m, {5: 1, 8: 2, 9: 3}[p.c[0]], p.a[1])
                h = z["rank"](
                    alg["lift"]({w: 1}, 5, 0)[1] for w in alg["terms"](5, p.D, p.s, 0)
                )
                n, i, o = ranks[p]
                if p.q == 4:
                    i += h
                else:
                    o += h
                assert i + o <= n
                ranks[p] = n, i, o
            return ranks

        run(rank, exe, prefix)


if __name__ == "__main__":
    main()
