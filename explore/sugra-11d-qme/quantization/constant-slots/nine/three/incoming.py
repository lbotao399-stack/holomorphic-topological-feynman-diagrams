"""Full incoming correction for n=3 strict fields plus three labelled arguments."""

from base import *
from collections import Counter
from functools import cache


@cache
def char(h, S):
    A = Counter()
    for m in f["Mprofiles"]((S, 0, 0), h, 2, S + 1, 0):
        A.update(f["mprod"](m, h))
    return A


def recompute():
    ensure()
    with subprocess.Popen(
        [str(base / "compact1009")],
        stdin=subprocess.PIPE,
        stdout=subprocess.PIPE,
        text=True,
    ) as p:
        for S in range(-2, 3):
            C = [char(j, S) for j in range(4)]
            U = set().union(*(set(x) for x in C))
            for mu in sorted(U):
                # Include every possible support, without an a priori lower-H list.
                A = [f["rank"](p, mu, j, 2, S + 1, 0) for j in range(4)]
                n = [d for d, x in A]
                r = [x for d, x in A]
                assert n == [x[mu] for x in C]
                H = [n[i] - r[i] - (r[i - 1] if i else 0) for i in range(4)]
                assert min(H) >= 0 and H[3] == prev().get(mu, 0), (mu, H)
                delta = H[2] - H[1] + H[0]
                assert delta == n[2] - n[1] + n[0] - r[2]
                print("earlier", *mu, *n, *r, *H, delta, flush=True)
        p.stdin.close()


def load():
    out = {}
    for line in (here / "incoming.log").read_text().splitlines():
        z = line.split()
        if not z or z[0] != "earlier":
            continue
        x = list(map(int, z[1:]))
        l = tuple(x[:3])
        n = x[3:7]
        r = x[7:11]
        H = x[11:15]
        delta = x[15]
        assert n == [char(j, sum(l))[l] for j in range(4)]
        assert H == [n[i] - r[i] - (r[i - 1] if i else 0) for i in range(4)]
        assert delta == n[2] - n[1] + n[0] - r[2] == H[2] - H[1] + H[0]
        if delta:
            out[l] = delta
    return out


def correction(l, E):
    return sum(
        v * f["prodL"](m, sum(l) + 1 - sum(m)).get(l, 0)
        for m, v in E.items()
        if sum(l) + 1 >= sum(m)
    )


if __name__ == "__main__":
    recompute()
