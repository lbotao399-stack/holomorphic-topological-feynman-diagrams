"""Degree-eleven planar vanishing at weights 64 and 68."""

import os
import shlex
import subprocess
import tempfile
from collections import Counter
from itertools import combinations
from pathlib import Path
from runpy import run_path
from typing import NamedTuple

here = Path(__file__).resolve().parent
src = here.parent
pair = run_path(str(src / "plane-witt-pair.py"))
single = pair["prior"]
base = pair["base"]
chars = pair["chars"]
rank = pair["rank"]


class Profile(NamedTuple):
    m: int
    b: int
    s: int
    j: int
    mark: int
    a: tuple
    c: tuple

    @property
    def D(self):
        return sum(self.a) - sum(self.c) - len(self.a) + 1

    @property
    def q(self):
        return self.j - 1 - self.m - len(self.a)


def profiles(T, m, b, s, mark):
    e = T + s - mark
    if m == 2:
        assert b == 1
        if e % 2 == 0:
            a = (e + 3,) + (3,) * mark + (0,) * s
            c = tuple(
                2 if i == 0 and j > mark else 0
                for i, j in combinations(range(len(a)), 2)
            )
            yield 1, a, c
        return
    # Reuse the weight-60 multiplicities with u degree e. Delete the extra
    # tail variables, including their incident edges, before computing D.
    extra = e - 30 - s
    assert extra >= 0
    gen = chars["blocks"] if m <= 4 else base["systems"]
    for mult, (_, a, c) in gen(m, b, s + extra):
        assert mult > 0 and len(a) == b + s + extra and not any(a[b:])
        edges = dict(zip(combinations(range(len(a)), 2), c, strict=True))
        keep = tuple(range(b)) + (None,) * mark + tuple(range(b, b + s))
        anew = tuple(3 if i is None else a[i] for i in keep)
        cnew = tuple(
            0 if i is None or j is None else edges[i, j]
            for i, j in combinations(keep, 2)
        )
        yield mult, anew, cnew


def jobs(T):
    totals = Counter()
    for m in range(2, 10):
        for j in [9, 10, 11] if m <= 3 else [11]:
            for mark in range(2):
                if mark:
                    if (m, j) not in [(2, 10), (3, 10), (3, 11), (4, 11)]:
                        continue
                    lower = {(2, 10): 3, (3, 10): 1, (3, 11): 3, (4, 11): 1}[m, j]
                else:
                    lower = 0
                for b in range(1, m):
                    for s in range(lower, j - m - b - mark):
                        if (
                            mark
                            and m == 3
                            and j == 11
                            and T == 32
                            and s == 3
                            and b == 1
                        ):
                            continue
                        for mult, a, c in profiles(T, m, b, s, mark):
                            job = Profile(m, b, s, j, mark, a, c)
                            assert 0 <= job.q and len(a) == b + s + mark
                            totals[job] += mult
    return totals


def algebra(job):
    m, b, _, _, _, a, _ = job
    if b == 1:
        single["mark"].__globals__["slots"] = m
        single["action"].cache_clear()
        return single
    assert b == 2
    pair["init"](m, 1 if a[1] == 2 else 2, a[1])
    return pair


def ranks(exe, prefix, systems, later=False):
    order = sorted(systems, key=lambda job: (len(job.a), job.s))
    buf = [prefix]
    for job in order:
        buf.append(
            " ".join(map(str, [len(job.a), job.s, job.q, job.D, *job.a, *job.c])) + "\n"
        )
    res = subprocess.run(
        [exe], input="".join(buf), stdout=subprocess.PIPE, check=True, text=True
    )
    fifth = Counter()
    bounds = {}
    for job, line in zip(order, res.stdout.splitlines(), strict=True):
        n, ri, ro = map(int, line.split())
        if job.D >= 35 and job.q >= 4 and len(job.a) > 1:
            assert not job.mark and len(job.a) <= 3 and job.D <= 40 and job.q <= 5
            alg = algebra(job)
            words = list(alg["terms"](5, job.D, job.s, 0))
            h = rank(alg["lift"]({w: 1}, 5, 0)[1] for w in words)
            fifth[len(words), h] += 1
            if not later:
                assert len(job.a) == 2 and job.D < 40 and len(words) == h == 1
            if job.q == 4:
                ri += h
            else:
                ro += h
        assert ri + ro <= n
        bounds[job] = n, ri, ro
    if later:
        print("Degree-five source dimension, rank, count")
        for k in sorted(fifth):
            print(*k, fifth[k])
    else:
        print("Univariate rank-one degree-five tests", fifth[1, 1])
    print("m degree marked profiles peak dimension incoming outgoing upper")
    groups = sorted({(a.m, a.j, a.mark) for a in systems})
    for g in groups:
        rows = {a: bounds[a] for a in systems if (a.m, a.j, a.mark) == g}
        total = sum((n - ri - ro) * systems[a] for a, (n, ri, ro) in rows.items())
        print(
            *g,
            len(rows),
            max(v[0] for v in rows.values()),
            *(sum(col) for col in zip(*rows.values(), strict=True)),
            total,
        )
        if g[2] or g[0] >= 5:
            assert total == 0
    return {a: v for a, v in bounds.items() if sum(v[1:]) < v[0]}


def marked_cycles(job, alg, exe, prefix, need):
    m, b, s, _, _, a, _ = job
    q, D = job.q - 1, job.D - m + 1
    marked = list(alg["terms"](q, D, s + 1, 1))
    if q == 0:
        for w in marked:
            yield {w: 1}
        return
    r = b + s + 2
    n = [m] if b == 1 else ([m - 1, 1] if a[1] == 2 else [2, 2])
    av = [*a[:b], 3] + [0] * (s + 1)
    cv = [
        n[i] * n[j] if j < b else n[i] if i < b and j > b else 0
        for i, j in combinations(range(r), 2)
    ]
    assert r - 1 <= 7 and q <= 4 and D <= 38
    data = prefix + " ".join(map(str, [r - 1, s + 1, q, need, D, *av, *cv])) + "\n"
    logs = subprocess.run(
        [exe], input=data, text=True, capture_output=True, check=True
    ).stdout.splitlines()
    assert len(logs) == need + 1 and int(logs[0].split()[0]) == len(marked)
    for line in logs[1:]:
        yield {w: c for w, c in zip(marked, map(int, line.split()), strict=True) if c}


def gain(job, bound, exe, prefix, need=None):
    alg = algebra(job)
    terms, lift = alg["terms"], alg["lift"]
    q, D, s = job.q, job.D, job.s
    n, ri, ro = bound
    assert n == len(tuple(terms(q, D, s, 0))) and q > 0
    incoming = [lift({w: 1}, q + 1, 0)[1] for w in terms(q + 1, D, s, 0)]
    assert rank([v.copy() for v in incoming]) == ri
    assert rank(lift({w: 1}, q, 0)[1] for w in terms(q, D, s, 0)) == ro
    if job.j == 10:
        assert D <= 40
        sizes = [len(tuple(terms(i, D, s, 0))) for i in range(6)]
        rr = [
            rank(lift({w: 1}, i, 0)[1] for w in terms(i, D, s, 0)) for i in range(6)
        ] + [0]
        for i, dim in enumerate(sizes):
            assert dim - rr[i] - rr[i + 1] == (n - ri - ro if i == q else 0)
        assert sum((-1) ** (i + q) * v for i, v in enumerate(sizes)) == n - ri - ro
        print("Euler", *sizes)
    images = []
    if need is None:
        need = n - ri - ro
    assert 0 < need <= n - ri - ro
    for h in marked_cycles(job, alg, exe, prefix, need):
        x, boundary = lift(h, q - 1, 1)
        assert not boundary
        alg["check_cycle"](x, 1)
        y = alg["mark"](x)
        alg["check_cycle"](y, 0)
        images.append(alg["project"](y, 0))
    return rank(incoming + images) - ri


def run(T, rankexe, exe, prefix):
    print("Weight", 2 * T)
    systems = jobs(T)
    survivors = ranks(rankexe, prefix, systems)
    inputs = Counter()
    outputs = Counter()
    print("m degree b s q D second_coefficient n in out mark_gain multiplicity")
    for job, bound in sorted(survivors.items()):
        m, b, s, j, mark, a, _ = job
        n, ri, ro = bound
        assert not mark and m <= 4
        if j == 9:
            assert (T, m, b, s) == (32, 2, 1, 0)
            continue
        if j == 10 and b == 2:
            assert (T, m, s) == (32, 3, 0)
            continue
        if j == 10:
            assert b == 1 and ((m == 2 and s in (2, 4)) or (m == 3 and s <= 1))
        else:
            assert j == 11 and b <= 2
            assert (
                (m == 2 and s == 6)
                or (m == 3 and s >= 2 and (T == 34 or s > 2 or b == 2))
                or m == 4
            )
        h = gain(job, bound, exe, prefix)
        assert 0 <= h <= n - ri - ro
        mult = systems[job]
        print(
            m,
            j,
            b,
            s,
            job.q,
            job.D,
            a[1] if b == 2 else 0,
            n,
            ri,
            ro,
            h,
            mult,
            flush=True,
        )
        if j == 10:
            assert h == n - ri - ro
            inputs[m + 1] += mult * h
        else:
            outputs[m] += mult * (n - ri - ro - h)
    assert outputs == inputs == {3: 3, 4: 16 if T == 32 else 6}
    for m in (2, 3, 4):
        print(
            "m",
            m,
            "kernel at most",
            outputs[m],
            "incoming at least",
            inputs[m],
            "remaining",
            0,
        )


def main(weights=(32, 34), test=run):
    if not __debug__:
        raise RuntimeError("Assertions required")
    maximum = 48 if max(weights) > 34 else 44
    for k in range(maximum + 1):
        for q in range(10 if k <= 44 else 5):
            base["hom"](q, k)
        base["hom"].cache_clear()
        base["solve"].cache_clear()
    print("Positive Witt bracket through weight 44 at", base["p"], flush=True)
    if maximum > 44:
        print("Additionally through weight 48 in degrees 0 to 4")
    prefix = pair["operations"]()
    with tempfile.TemporaryDirectory() as tmp:
        core = (src / "plane-witt.cpp").read_text().split("int main()")[0]
        bins = []
        for body in (here / "ranks.cpp", src / "plane-witt-pair.cpp"):
            cpp = Path(tmp) / body.name
            cpp.write_text(core + body.read_text())
            exe = cpp.with_suffix("")
            subprocess.run(
                [
                    *shlex.split(os.environ.get("CXX", "c++")),
                    "-O2",
                    "-std=c++20",
                    str(cpp),
                    "-o",
                    str(exe),
                ],
                check=True,
            )
            bins.append(exe)
        for T in weights:
            test(T, *bins, prefix)


if __name__ == "__main__":
    main()
