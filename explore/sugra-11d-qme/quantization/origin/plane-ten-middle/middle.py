"""Marked detection and incoming ranks for plane degree ten at weights 46 through 66."""

from collections import Counter
from itertools import combinations
from pathlib import Path
from runpy import run_path

src = Path(__file__).resolve().parents[1]
nine = run_path(str(src / "plane-nine" / "finite.py"))
prior = nine["prior"]
Profile = prior["Profile"]
one = prior["chars"]["one"]
forms = prior["chars"]["forms"]
rank = prior["rank"]


def profiles(T, m, j, start=0, h=0):
    if m <= 3:
        yield from nine["profiles"](T, m, j, start, h)
        return
    assert m == 4
    for b in range(1, m):
        for s in range(start, j - m - b - h):
            e = T + s - h

            def profile(mult, n, dg, shift, b=b, s=s):
                a = (
                    tuple(
                        2 * k - k * (k - 1) // 2 + v + d
                        for k, v, d in zip(n, dg, shift, strict=True)
                    )
                    + (3,) * h
                    + (0,) * s
                )
                c = tuple(
                    n[i] * n[t] if t < b else n[i] if i < b and t >= b + h else 0
                    for i, t in combinations(range(len(a)), 2)
                )
                assert mult > 0
                return Profile(m, b, s, j, h, a, c), mult

            if b == 1:
                for d in range(4):
                    yield profile(one(m, d, e), [m], [e], [d])
            elif b == 2:
                for i in (0, 1):
                    yield profile(forms(e - 3 - 2 * i), [3, 1], [e, 0], [i, 0])
                if e % 2 == 0:
                    for y in range(2, e // 2 + 1, 2):
                        yield profile(1, [2, 2], [e - y, y], [0, 0])
            elif e % 2 == 0:
                yield profile(1, [2, 1, 1], [e, 0, 0], [0, 0, 0])


def gain(p, bound, exe, prefix):
    n, ri, ro = bound
    alg = prior["algebra"](p)
    lift = alg["lift"]
    terms = alg["terms"]
    incoming = [lift({w: 1}, p.q + 1, 0)[1] for w in terms(p.q + 1, p.D, p.s, 0)]
    assert rank([w.copy() for w in incoming]) == ri
    assert n == len(list(terms(p.q, p.D, p.s, 0)))
    assert rank(lift({w: 1}, p.q, 0)[1] for w in terms(p.q, p.D, p.s, 0)) == ro
    images = []
    for h in prior["marked_cycles"](p, alg, exe, prefix, n - ri - ro):
        v, bd = lift(h, p.q - 1, 1)
        assert not bd
        alg["check_cycle"](v, 1)
        y = alg["mark"](v)
        alg["check_cycle"](y, 0)
        images.append(alg["project"](y, 0))
    return rank(incoming + images) - ri


def euler(p, dim):
    assert p.j == 9 and p.b == 1 and p.D <= 35
    alg = prior["algebra"](p)
    sizes = []
    ranks = []
    for q in range(6):
        terms = list(alg["terms"](q, p.D, p.s, 0))
        sizes.append(len(terms))
        ranks.append(rank(alg["lift"]({w: 1}, q, 0)[1] for w in terms))
    ranks.append(0)
    for q in range(6):
        assert sizes[q] - ranks[q] - ranks[q + 1] == (dim if q == p.q else 0)
    assert sum((-1) ** (q + p.q) * n for q, n in enumerate(sizes)) == dim
    print("Euler", *sizes)


def run(T, rankexe, exe, prefix):
    systems = Counter()
    for m in (2, 3, 4):
        if m == 4 and T >= 25:
            continue
        for j in (8, 9, 10) if m <= 3 else (10,):
            systems.update(dict(profiles(T, m, j)))
    print("Weight", 2 * T)
    survivors = prior["ranks"](rankexe, prefix, systems)
    marked = Counter()
    for p in survivors:
        if T == 24 and p.m == 2 and p.j == 10:
            assert p.s in (4, 6)
            continue
        assert p.j in (9, 10) and p.b <= 2 and p.q > 0
        for w, mult in profiles(T, p.m, p.j, p.s + 1, 1):
            if w.s == p.s + 1 and w.b < p.b:
                continue
            marked[w] = mult
    if marked:
        assert not prior["ranks"](rankexe, prefix, marked)
    kernel = Counter()
    inputs = Counter()
    print("m j b s q D dimension incoming outgoing marked copies")
    for p, bound in sorted(survivors.items()):
        if T == 24 and p.m == 2 and p.j == 10:
            continue
        n, ri, ro = bound
        v = n - ri - ro
        if p.j == 9:
            assert not any(w.m == p.m and w.j == 10 and w.s <= p.s for w in survivors)
            euler(p, v)
        h = gain(p, bound, exe, prefix)
        assert 0 <= h <= v
        print(p.m, p.j, p.b, p.s, p.q, p.D, n, ri, ro, h, systems[p])
        if p.j == 9:
            assert h == v
            inputs[p.m + 1] += h * systems[p]
        else:
            kernel[p.m] += (v - h) * systems[p]
    assert kernel == inputs
    print(
        "m3 and m4 incoming ranks equal kernel bounds", kernel[3], kernel[4], flush=True
    )


if __name__ == "__main__":
    prior["main"](range(23, 34), run)
