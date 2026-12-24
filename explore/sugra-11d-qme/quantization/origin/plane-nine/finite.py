"""Finite part of the plane degree-nine test, including the incoming ranks."""

import os
import subprocess
from collections import Counter
from itertools import combinations
from pathlib import Path
from runpy import run_path
from tempfile import TemporaryDirectory

src = Path(__file__).resolve().parents[1]
prior = run_path(str(src / "plane-witt-64-68" / "check.py"))
one = prior["chars"]["one"]
Profile = prior["Profile"]


def small():
    directory = (
        (src / "plane-witt.py").resolve().parents[2]
        / "further-twist"
        / "coherence"
        / "translations"
    )
    dimensions = run_path(str(directory / "verify.py"))["dimensions"]
    print("Weight degree-nine dimension outgoing incoming")
    with TemporaryDirectory() as td:
        exe = Path(td) / "ranks"
        subprocess.run(
            [
                os.environ.get("CXX", "c++"),
                "-std=c++20",
                "-O2",
                str(directory / "ranks.cpp"),
                "-o",
                str(exe),
            ],
            check=True,
        )
        for w in range(2, 18, 2):
            d = dimensions(w, 2)
            ranks = []
            for j in (9, 10):
                line = subprocess.check_output(
                    [str(exe), str(w), str(j), "251"], text=True
                )
                assert line.startswith(
                    f"cap 2 weight {w} degree {j} dimensions {d[j]} {d[j - 1]} rank "
                )
                assert line.split()[11:13] == ["mod", "251"]
                ranks.append(int(line.split()[10]))
            print(w, d[9], *ranks)
            assert d[9] - sum(ranks) == int(w == 14)


def profiles(T, m, j, start=0, h=0):
    for b in range(1, m):
        for s in range(start, j - m - b - h):
            e = T + s - h
            if m == 2 or b == 2:
                if e % 2:
                    continue
                n = [2] if m == 2 else [2, 1]
                parts = [(1, [e + 3] + [2] * (b - 1))]
            else:
                n = [3]
                parts = [(one(3, d, e), [e + 3 + d]) for d in range(2)]
            for mult, a in parts:
                assert mult > 0
                a = tuple(a + [3] * h + [0] * s)
                c = tuple(
                    n[i] * n[k] if k < b else n[i] if i < b and k >= b + h else 0
                    for i, k in combinations(range(len(a)), 2)
                )
                yield Profile(m, b, s, j, h, a, c), mult


def euler(job, dim):
    assert job.j == 8 and job.m == 2 and job.b == 1 and job.D <= 20
    alg = prior["algebra"](job)
    ranks = []
    sizes = []
    for q in range(5):
        words = list(alg["terms"](q, job.D, job.s, 0))
        sizes.append(len(words))
        ranks.append(prior["rank"](alg["lift"]({w: 1}, q, 0)[1] for w in words))
    assert ranks[-1] == 0 and sizes[-1] == 0
    for q in range(4):
        assert sizes[q] - ranks[q] - ranks[q + 1] == (dim if q == job.q else 0)
    assert sum((-1) ** (k + job.q) * n for k, n in enumerate(sizes)) == dim
    print("Incoming Euler dimensions", *sizes)


def run(_, rankexe, exe, prefix):
    for T in range(16, 34):
        systems = Counter()
        for m in (2, 3):
            for j in [7, 8, 9] if m == 2 and T in (16, 17, 19) else [9]:
                systems.update(dict(profiles(T, m, j)))
        print("Weight", 2 * T)
        terms = prior["ranks"](rankexe, prefix, systems)
        marked = Counter()
        for job in terms:
            if T == 17 and job.m == 2 and job.j == 9:
                assert job.s in (3, 5)
                continue
            marked.update(dict(profiles(T, job.m, job.j, job.s + 1, 1)))
        if marked:
            assert not prior["ranks"](rankexe, prefix, marked)
        incoming = 0
        kernel = Counter()
        print("m j b s q D dimension in out marked multiplicity")
        for job, bound in sorted(terms.items()):
            n, ri, ro = bound
            v = n - ri - ro
            if T == 17 and job.m == 2 and job.j == 9:
                assert job.s in (3, 5)
                continue
            if job.j == 8:
                assert (T, job.m, job.s) in [(16, 2, 2), (17, 2, 1), (19, 2, 1)]
                euler(job, v)
            else:
                assert job.j == 9
                if job.m == 2 and T in (16, 17, 19):
                    assert job.s > 2
            h = prior["gain"](job, bound, exe, prefix)
            assert 0 <= h <= v
            print(job.m, job.j, job.b, job.s, job.q, job.D, n, ri, ro, h, systems[job])
            if job.j == 8:
                assert h == v
                incoming += h * systems[job]
            else:
                kernel[job.m] += (v - h) * systems[job]
        assert kernel[2] == 0
        assert kernel[3] == incoming == int(T in (16, 17, 19))
        print("m3 kernel bound and incoming rank", kernel[3], incoming)


if __name__ == "__main__":
    small()
    prior["main"]((16,), run)
