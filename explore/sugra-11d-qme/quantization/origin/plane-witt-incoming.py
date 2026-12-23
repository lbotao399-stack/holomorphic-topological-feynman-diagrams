"""Incoming transverse differential in weight sixty and degree eleven."""

import os
import shlex
import subprocess
import tempfile
from itertools import combinations
from pathlib import Path
from runpy import run_path

src = Path(__file__).resolve()
pair = run_path(str(src.with_name("plane-witt-pair.py")))
single = pair["prior"]
chars = pair["chars"]
rank = pair["rank"]


def profiles(m, b, s, marked):
    if m == 2:
        if (s - marked) % 2:
            return
        a = [33 + s - marked] + [3] * marked + [0] * s
        c = [
            2 if i == 0 and j > marked else 0 for i, j in combinations(range(len(a)), 2)
        ]
        yield 1, (sum(a) - sum(c), a, c)
    elif marked:
        for entry in single["marked_profiles"](m, b, s):
            yield 1, entry
    else:
        yield from chars["blocks"](m, b, s)


def verify_spaces(exe, prefix):
    jobs = []
    data = prefix
    for m in [2, 3]:
        for marked in [0, 1]:
            degrees = [10] if marked else [9, 10, 11]
            start = (5 if m == 2 else 1) if marked else 0
            for b in range(1, m):
                for s in range(start, 11 - m - b - marked):
                    for mult, (L, a, c) in profiles(m, b, s, marked):
                        r = b + s + marked
                        D = L - r + 1
                        for deg in degrees:
                            q = deg - 1 - m - r
                            if q < 0:
                                continue
                            jobs.append((m, b, s, marked, mult, deg, q, D, a[0]))
                            # The common evaluator reads 10 minus the first
                            # parameter and r as its requested Witt degree.
                            data += (
                                f"{10 - r - q} {r} {b + marked} 1\n"
                                + " ".join(map(str, [mult, L, *a, *c]))
                                + "\n"
                            )
    result = subprocess.run(
        [str(exe)], input=data, text=True, capture_output=True, check=True
    )
    counted = {}
    for job, line in zip(jobs, result.stdout.splitlines(), strict=True):
        m, b, s, marked, mult, deg, q, D, a = job
        x, r, k, n, _peak, dim, ri, ro, upper = map(int, line.split())
        assert q == 10 - r - x and n == 1 and k == b + marked
        assert upper == mult * (dim - ri - ro)
        if marked or deg == 9:
            assert upper == 0
        elif deg == 10:
            if upper:
                assert (m, b, s) in [(2, 1, 4), (3, 1, 1), (3, 1, 2), (3, 2, 0)]
        elif m == 2 or s < 2 or (s == 2 and b == 1):
            assert upper == 0
        counted[m, marked, deg] = counted.get((m, marked, deg), 0) + upper
    print("Source bounds in degrees 9 10 11 and marked preceding bound")
    for m in [2, 3]:
        t = tuple(counted[m, 0, k] for k in [9, 10, 11]) + (counted[m, 1, 10],)
        assert t == ((0, 3, 0, 0) if m == 2 else (0, 21, 61, 0))
        print(m, *t)


def run():
    if not __debug__:
        raise RuntimeError("Assertions required")
    with tempfile.TemporaryDirectory() as td:
        prefix = pair["operations"]()
        base = src.with_name("plane-witt.cpp")
        cpp = Path(td) / "pair.cpp"
        cpp.write_text(
            base.read_text().split("int main()")[0]
            + src.with_name("plane-witt-pair.cpp").read_text()
        )
        exe = Path(td) / "pair"
        rankexe = Path(td) / "rank"
        for target, source in [(exe, cpp), (rankexe, base)]:
            subprocess.run(
                [
                    *shlex.split(os.environ.get("CXX", "c++")),
                    "-std=c++20",
                    "-O2",
                    str(source),
                    "-o",
                    str(target),
                ],
                check=True,
            )
        verify_spaces(rankexe, prefix)
        print(
            "m b s D q Euler dimensions outgoing incoming marked_cycles image multiplicity"
        )
        hit = {2: 0, 3: 0}
        for m, b, t, d, need, count in [
            (2, 1, 4, 0, 3, 1),
            (3, 1, 1, 0, 1, 5),
            (3, 1, 1, 1, 1, 5),
            (3, 1, 2, 0, 1, 5),
            (3, 1, 2, 1, 1, 5),
            (3, 2, 0, 0, 1, 1),
        ]:
            alg = single if b == 1 else pair
            if b == 1:
                # The old action closes over the number of transverse positions.
                alg["mark"].__globals__["slots"] = m
                alg["action"].cache_clear()
            else:
                alg["init"](m, 1, 2)
            terms = alg["terms"]
            lift = alg["lift"]
            D = 30 - (b - 1) + 2 * m - m * (m - 1) // 2 - m * t + d
            q = 9 - m - b - t
            assert D < 35
            source = list(terms(q, D, t, 0))
            num = [len(tuple(terms(i, D, t, 0))) for i in range(5)]
            euler = sum((-1) ** (i + q) * v for i, v in enumerate(num))
            for i in range(5):
                if i != q:
                    a = rank(lift({w: 1}, i, 0)[1] for w in terms(i, D, t, 0))
                    z = rank(lift({w: 1}, i + 1, 0)[1] for w in terms(i + 1, D, t, 0))
                    assert num[i] == a + z
            out = rank(lift({w: 1}, q, 0)[1] for w in source)
            incoming = [lift({w: 1}, q + 1, 0)[1] for w in terms(q + 1, D, t, 0)]
            rank_in = rank([row.copy() for row in incoming])
            assert len(source) - rank_in - out == euler == need
            if b == 1 and m == 3:
                assert chars["one"](m, d, 30 + t) == count
            x = D - m + 1
            marked = list(terms(q - 1, x, t + 1, 1))
            r = t + 2 + b
            n = [m] if b == 1 else [m - 1, 1]
            av = [0] + [2] * (b - 1) + [3] + [0] * (t + 1)
            cv = [
                n[i] * n[j] if j < b else n[i] if i < b and j > b else 0
                for i, j in combinations(range(r), 2)
            ]
            nums = [r - 1, t + 1, q - 1, need, x, *av, *cv]
            ac = subprocess.run(
                [str(exe)],
                input=prefix + " ".join(map(str, nums)) + "\n",
                text=True,
                capture_output=True,
                check=True,
            ).stdout.splitlines()
            assert len(ac) == need + 1 and int(ac[0].split()[0]) == len(marked)
            images = []
            for line in ac[1:]:
                h = {
                    w: c
                    for w, c in zip(marked, map(int, line.split()), strict=True)
                    if c
                }
                n0, bd = lift(h, q - 1, 1)
                assert not bd
                alg["check_cycle"](n0, 1)
                y = alg["mark"](n0)
                alg["check_cycle"](y, 0)
                images.append(alg["project"](y, 0))
            gain = rank(incoming + images) - rank_in
            assert gain == need
            hit[m] += gain * count
            print(
                m,
                b,
                t,
                D,
                q,
                euler,
                ",".join(map(str, num)),
                out,
                rank_in,
                len(images),
                gain,
                count,
            )
        assert hit == {2: 3, 3: 21}
        print(
            "Incoming ranks",
            hit[2],
            hit[3],
            "remaining bounds",
            9 - hit[2],
            21 - hit[3],
        )


if __name__ == "__main__":
    run()
