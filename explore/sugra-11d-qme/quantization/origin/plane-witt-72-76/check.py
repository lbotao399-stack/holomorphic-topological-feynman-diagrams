"""Degree-eleven planar vanishing at weights 72 and 76."""

from collections import Counter
from pathlib import Path
from runpy import run_path

prior = run_path(
    str(Path(__file__).resolve().parents[1] / "plane-witt-64-68" / "check.py")
)


def jobs(T):
    systems = prior["jobs"](T)
    # The previous replay starts at three marked tails for m=3. At weight
    # 76 we need two tails in either active degree and one at b=2.
    extra = [(2, 1, 5)]
    if T == 38:
        extra.extend([(3, 1, 2), (3, 2, 2), (3, 2, 1)])
    for m, b, s in extra:
        for mult, a, c in prior["profiles"](T, m, b, s, 1):
            job = prior["Profile"](m, b, s, 11, 1, a, c)
            assert job.q >= 0 and job not in systems
            systems[job] = mult
    for job in systems:
        assert job.D <= 44 or job.q <= 3
        if job.m == 2 and job.mark and job.j == 11:
            assert job.s == 5
    return systems


def run(T, rankexe, exe, prefix):
    print("Weight", 2 * T, flush=True)
    systems = jobs(T)
    survivors = prior["ranks"](rankexe, prefix, systems, later=True)
    incoming = Counter()
    kernel = Counter()
    print("m degree b s q D second_coefficient n in out mark_gain multiplicity")
    for job, bound in sorted(survivors.items()):
        m, b, s, j, mark, a, _ = job
        n, ri, ro = bound
        assert not mark and m <= 4 and b <= 2
        if j == 10:
            assert b == 1 and ((m == 2 and s == 2) or (T == 36 and m == 3 and s == 0))
        else:
            assert j == 11
            assert (
                (m == 2 and s in (4, 6))
                or (m == 3 and (s >= 2 or (T == 38 and b == 2 and s == 0)))
                or m == 4
            )
        mult = systems[job]
        need = n - ri - ro
        if (m, b, s, j) == (3, 2, 2, 11):
            need -= 3
        if (m, b, s, j, a[1] if b == 2 else 0) == (4, 2, 0, 11, 2):
            assert T == 36 and mult == 5 and need == 1
            h = 0
        else:
            h = prior["gain"](job, bound, exe, prefix, need)
            assert h == need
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
            incoming[m + 1] += mult * h
        else:
            kernel[m] += mult * (n - ri - ro - h)
    assert kernel == incoming == Counter({3: 3, 4: 5 if T == 36 else 0})
    for m in (2, 3, 4):
        print(
            "m",
            m,
            "kernel at most",
            kernel[m],
            "incoming at least",
            incoming[m],
            "remaining",
            0,
        )


if __name__ == "__main__":
    prior["main"]((36, 38), run)
