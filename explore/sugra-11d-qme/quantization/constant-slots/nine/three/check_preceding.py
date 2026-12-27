"""Rational saturation at all previously nonzero h=3, a=2 types."""

from base import *
from argparse import ArgumentParser


def records(name, tag):
    out = []
    for line in (here / f"{name}.log").read_text().splitlines():
        z = line.split()
        if z and z[0] == tag:
            out.append(tuple(map(int, z[1:8] if tag == "rational" else z[1:])))
    return out


def inspect(lines):
    for rec in lines:
        a, x, b, y, c, z, d, w, u, v, t = rec
        assert (
            (b - x - y, c - y - z, d - z - w) == (u, v, t) and u == 0 and min(v, t) >= 0
        )


def verify():
    A = {k: v for k, v in prev().items() if v}
    adjacent = records("adjacent", "adj")
    sectors = records("exchange", "sector")
    exact = records("exact3", "rational")
    H = {x[:3]: x[3:] for x in adjacent}
    E = {x[:4]: x[4:] for x in sectors}
    R = {x[:4]: x[4:] for x in exact}
    assert (
        len(H) == len(adjacent) == 49
        and len(E) == len(sectors) == 12
        and len(R) == len(exact) == 5
    )
    inspect(H.values())
    inspect(E.values())
    assert A == {k: x[-2] for k, x in H.items()}
    assert {k + (e,) for k, x in H.items() if x[-1] for e in (-1, 1)} == set(E)
    for k, v in H.items():
        if v[-1]:
            assert tuple(x + y for x, y in zip(E[k + (-1,)], E[k + (1,)])) == v
    assert {k for k, x in E.items() if x[-1] and x[-2]} == set(R)
    for k, x in R.items():
        y = E[k]
        assert x == (y[4], y[6], y[5])
    print(
        "exact",
        len(H),
        sum(A.values()),
        [sum(v for k, v in A.items() if sum(k) == s) for s in range(1, 6)],
        flush=True,
    )


if __name__ == "__main__":
    a = ArgumentParser()
    a.add_argument("--ranks", action="store_true")
    args = a.parse_args()
    verify()
    if args.ranks:
        if not (base / "compact1009").exists() or not (base / "compact.cpp").exists():
            subprocess.run(
                [sys.executable, "-B", "compact.py", "1009"], cwd=base, check=True
            )
        for name in ("adjacent", "exchange", "exact3"):
            r = subprocess.run(
                [sys.executable, "-Bu", name + ".py"],
                cwd=here,
                text=True,
                stdout=subprocess.PIPE,
                check=True,
            )
            trim = lambda z: [
                l.split()[:-1] if name == "exact3" else l.split()
                for l in z.splitlines()
                if l.startswith(("adj ", "sector ", "rational "))
            ]
            assert trim(r.stdout) == trim((here / f"{name}.log").read_text())
            print("verified", name, flush=True)
