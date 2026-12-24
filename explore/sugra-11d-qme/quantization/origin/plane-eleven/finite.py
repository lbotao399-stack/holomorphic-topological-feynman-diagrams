"""Ordinary exceptions, Euler dimensions, lifting tests and incoming ranks."""

from collections import Counter
from itertools import combinations
from pathlib import Path
from runpy import run_path

lib = run_path(str(Path(__file__).with_name("common.py")))
cap = run_path(str(lib["src"] / "plane-ten" / "cap.py"))
Profile = lib["Profile"]
profiles = lib["profiles"]


def prefix(fixed):
    ops = []
    for q in range(1, 7):
        for k, entries in fixed["inter"](q).items():
            for t, items in entries.items():
                for w, c in items:
                    ops.append((k, t, c % 251, len(w), *w))
    return str(len(ops)) + "\n" + "".join(" ".join(map(str, row)) + "\n" for row in ops)


def jobs():
    for T in range(40, 76, 2):
        for m in (2, 3):
            for p, mult in profiles(T, m, 11):
                b, s, D = p.b, p.s, p.D
                if m == 2:
                    needed = (
                        (s == 0 and D == 77)
                        or (s == 2 and D < 62)
                        or (s == 4 and D < 46)
                    )
                elif b == 1:
                    needed = (s == 0 and D in (51, 57)) or (
                        1 <= s <= 3 and D < (51, 44, 37)[s - 1]
                    )
                else:
                    needed = (s == 0 and T <= 54) or (s == 2 and D < 41)
                if needed:
                    yield T, p, mult


def incoming():
    for T, s in ((40, 2), (42, 2), (44, 2), (48, 0), (54, 0)):
        (p,) = [p for p, n in profiles(T, 2, 10) if p.s == s and n == 1]
        yield T, p


def auxiliary(T, p):
    m, b, s, q, D = p.m, p.b, p.s, p.q, p.D
    aux = cap["auxiliary"]
    if b == 1:
        if s > 1:
            yield "pole", aux(p, D - s + 1, q, s - 1, 0)
        if m == 3:
            yield "origin", aux(p, D - s - 1, q - 1, s, 0)
        yield "kernel", aux(p, D - m - s, q - 2, s + 1, 1)
    else:
        assert (m, b, s) == (3, 2, 0) and D + 1 not in (51, 57)
        diagonal = Profile(m, 1, 0, q + 2 + m, 1, (D + 1, 3), (4,))
        kernel = Profile(m, 2, 1, q + 3 + m, 1, (D + 1, 2, 3, 0), (2, 0, 2, 0, 1, 1))
        assert (diagonal.q, diagonal.D) == (q - 1, D - 1)
        assert (kernel.q, kernel.D) == (q - 2, D - 3)
        yield "diagonal", diagonal
        yield "pair-kernel", kernel
    for w, _ in profiles(T, m, 11, s + 1, 1):
        if b > w.b and w.s == s + 1:
            continue
        yield "preceding", w


def pieces(p, fixed):
    for v in lib["pieces"](p):
        if v != p and v.s == len(v.a) - 1:
            assert not any(v.a[1:])
            shifts = [0] * len(v.a)
            for (i, j), z in zip(combinations(range(len(v.a)), 2), v.c, strict=True):
                assert not i or z == 0
                shifts[j] += z
            assert v.D >= fixed["bound"](v.q, (1,) * v.s, tuple(shifts[1:]))
        else:
            yield v


def direct(T, p):
    return p.m == 2 and ((p.s == 4 and T <= 44) or (p.s == 2 and 48 <= T <= 52))


def main(fixed):
    data = prefix(fixed)
    with lib["build"](lib["here"] / "ranks.cpp") as exe:

        def test(seq):
            return lib["ranks"](exe, data, sorted(set(seq)))

        jobs1 = list(jobs())
        ranks = test(p for T, p, n in jobs1)
        inputs = Counter()
        print("Incoming T s q D dimensions and Euler lower bound")
        for T, p in incoming():
            if not p.s:
                assert p.q == 6 and p.D in (51, 57)
                dims = [0] * 6 + [1]
                gain = 1
            else:
                assert p.D < 51
                values = test(p._replace(j=p.j - p.q + i) for i in range(6))
                dims = []
                for i in range(6):
                    n, ri, ro = values[p._replace(j=p.j - p.q + i)]
                    assert i == p.q or n == ri + ro
                    dims.append(n)
                gain = sum((-1) ** (p.q + i) * n for i, n in enumerate(dims))
            assert gain > 0
            assert all(
                t != T or w.m != 2 or w.s > p.s or ranks[w][0] == sum(ranks[w][1:])
                for t, w, _ in jobs1
            )
            inputs[T] += gain
            print(T, p.s, p.q, p.D, *dims, gain)
        print("Ordinary systems", len(jobs1))
        print("T m b s q D copies dimension incoming outgoing upper test")
        residual = Counter()
        tests = {}
        for T, p, n in jobs1:
            dim, ri, ro = ranks[p]
            if dim == ri + ro:
                continue
            h = dim - ri - ro
            if p.b == 2 and (p.s == 2 or T in (48, 54)):
                label = "incoming"
                residual[T] += n * h
            else:
                label = "direct" if direct(T, p) else "insertion"
                for key, w in auxiliary(T, p):
                    assert w.q >= 0 and w.D >= 0
                    if label == "direct" and key != "preceding":
                        continue
                    tests[key, w] = list(pieces(w, fixed))
            print(T, p.m, p.b, p.s, p.q, p.D, n, dim, ri, ro, h, label)
        assert inputs == residual
        allranks = test(v for seq in tests.values() for v in seq)
        for n, ri, ro in allranks.values():
            assert n == ri + ro
        print("Incoming equals remaining kernel", sorted(inputs.items()))
        print(
            "Tests: name count clipped systems largest dimension total incoming outgoing"
        )
        for key in sorted({k for k, w in tests}):
            vals = [seq for (k, w), seq in tests.items() if k == key]
            results = [allranks[v] for seq in vals for v in seq]
            print(
                key,
                len(vals),
                len(results),
                max(n for n, i, o in results),
                sum(i for n, i, o in results),
                sum(o for n, i, o in results),
            )
